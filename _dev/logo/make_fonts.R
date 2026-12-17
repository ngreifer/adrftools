## Round 2: deep blue, one band, S-shaped curve running edge to edge above the name.
## Writes gallery-fonts.html, which shows the same design set in different fonts. The
## page fits each name to the same width in the browser, since fonts differ in advance
## width; the fitted size is printed under each logo.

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

logo_svg <- function(id, family, weight) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="300" height="300">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '  </g>\n',
    '  <text class="name" x="500" y="745" text-anchor="middle" fill="#FFFFFF" ',
    'font-family="%s" font-weight="%s" font-size="120">adrftools</text>\n',
    '</svg>'),
    id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]], pal[["fill"]],
    id, band_d, curve_d, family, weight)
}

fonts <- list(
  "Monospace" = list(
    list("'Fira Code'", 500, "Fira Mono / Fira Code Medium", "the cobalt and WeightIt font"),
    list("'Fira Code'", 700, "Fira Mono / Fira Code Bold", ""),
    list("'PT Mono'", 700, "PT Mono Bold", ""),
    list("Menlo", 700, "Menlo Bold", "DejaVu Sans Mono is its free twin"),
    list("Consolas", 700, "Consolas Bold", "")
  ),
  "Monospace, designer (Google Fonts, OFL)" = list(
    list("'JetBrains Mono'", 700, "JetBrains Mono Bold", ""),
    list("'IBM Plex Mono'", 600, "IBM Plex Mono SemiBold", ""),
    list("'Space Mono'", 700, "Space Mono Bold", ""),
    list("'DM Mono'", 500, "DM Mono Medium", ""),
    list("'Geist Mono'", 600, "Geist Mono SemiBold", "")
  ),
  "Sans serif" = list(
    list("Futura", 500, "Futura Medium", "simultaneous uses Futura Bold"),
    list("'Avenir Next'", 700, "Avenir Next Bold", ""),
    list("'Avenir Next'", 800, "Avenir Next Heavy", ""),
    list("'Gill Sans'", 600, "Gill Sans SemiBold", ""),
    list("'Century Gothic'", 700, "Century Gothic Bold", ""),
    list("Eurostile", 700, "Eurostile Bold", ""),
    list("Lato", 900, "Lato Black", ""),
    list("Optima", 700, "Optima Bold", ""),
    list("'Helvetica Neue'", 700, "Helvetica Neue Bold", "")
  ),
  "Sans serif, designer (Google Fonts, OFL)" = list(
    list("'Inter'", 700, "Inter Bold", ""),
    list("'Manrope'", 700, "Manrope Bold", ""),
    list("'Space Grotesk'", 700, "Space Grotesk Bold", ""),
    list("'Outfit'", 600, "Outfit SemiBold", ""),
    list("'DM Sans'", 700, "DM Sans Bold", ""),
    list("'Plus Jakarta Sans'", 700, "Plus Jakarta Sans Bold", ""),
    list("'Sora'", 600, "Sora SemiBold", ""),
    list("'Geist'", 600, "Geist SemiBold", "")
  )
)

## The downloaded fonts are installed in ~/Library/Fonts and used by family name.

cells <- function(group) {
  vapply(seq_along(group), function(i) {
    f <- group[[i]]
    id <- gsub("[^a-z0-9]", "", tolower(paste0(f[[3L]], i)))
    sprintf('<figure>%s<figcaption><b>%s</b><br><small>%s</small><br><small class="size"></small></figcaption></figure>',
            logo_svg(id, f[[1L]], f[[2L]]), f[[3L]], f[[4L]])
  }, character(1L)) |>
    paste(collapse = "\n")
}

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo fonts</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:8px 18px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: font options</h2>\n',
  paste(vapply(names(fonts), function(g) {
    sprintf('<h3>%s</h3>\n<div class="grid">\n%s\n</div>', g, cells(fonts[[g]]))
  }, character(1L)), collapse = "\n"),
  '\n<script>\n',
  '// Fit every name to the same width, so fonts are compared at the size they would be used.\n',
  'document.fonts.ready.then(() => {\n',
  '  for (const t of document.querySelectorAll("text.name")) {\n',
  '    const s = Math.min(170, 120 * 600 / t.getBBox().width);\n',
  '    t.setAttribute("font-size", s.toFixed(0));\n',
  '    t.closest("figure").querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-fonts.html"), sep = "")
