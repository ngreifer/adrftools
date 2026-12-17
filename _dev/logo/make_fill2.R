## Round 11: more ways to fill the gap under the right half of the curve in the Jost
## Medium design, avoiding anything about the treatment, the outcome, or data points.
## Mostly pure design elements (shading, hatching, grid, echo lines, a lower curve),
## plus one thing adrftools does compute: a contrast between the curve at two doses.
## Writes gallery-fill2.html. Jost is installed in ~/Library/Fonts.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

pal <- c(fill = "#5AA3DA", border = "#C4DFF4")

hex_pts <- local({
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.1f,%.1f", 500 + 438 * cos(a), 500 + 438 * sin(a)), collapse = " ")
})

mu <- function(x) 0.10 + 0.74 / (1 + exp(-7 * (x - 0.42)))
hw <- function(x) 0.075 + 0.45 * (x - 0.45)^2

xs <- seq(0, 1, length.out = 120L)
box0 <- c(x0 = 90, x1 = 910, y0 = 185, y1 = 600)

sx <- function(x, box = box0) box[["x0"]] + x * (box[["x1"]] - box[["x0"]])
sy <- function(y, box = box0) box[["y1"]] - y * (box[["y1"]] - box[["y0"]])

poly_d <- function(x, y, box = box0) {
  paste0("M", paste(sprintf("%.1f,%.1f", sx(x, box), sy(y, box)), collapse = " L"))
}

curve_d <- function(box = box0) poly_d(xs, mu(xs), box)
band_d <- function(box = box0) {
  paste0(poly_d(c(xs, rev(xs)), c(mu(xs) + hw(xs), mu(rev(xs)) - hw(rev(xs))), box), " Z")
}

## The region under the curve, down to the plot's floor at 600, used to shade, hatch
## or clip.
under_d <- paste0(curve_d(), " L910,600 L90,600 Z")

variants <- list()

variants$none <- list("As it is", "", defs = "", layer = "")

variants$shade <- list(
  "Shaded area", "the area under the curve, a lighter tint fading toward the name",
  defs = paste0(
    '<linearGradient id="shade-ID" gradientUnits="userSpaceOnUse" x1="0" y1="250" x2="0" y2="640">',
    '<stop offset="0" stop-color="#FFFFFF" stop-opacity="0.28"/>',
    '<stop offset="1" stop-color="#FFFFFF" stop-opacity="0"/></linearGradient>'),
  layer = sprintf('<path d="%s L910,640 L90,640 Z" fill="url(#shade-ID)"/>', curve_d())
)

variants$hatch <- list(
  "Hatched area", "fine diagonal lines under the curve",
  defs = paste0(
    '<pattern id="hatch-ID" width="34" height="34" patternUnits="userSpaceOnUse" ',
    'patternTransform="rotate(45)"><path d="M0,0 L0,34" stroke="#FFFFFF" stroke-opacity="0.22" ',
    'stroke-width="6"/></pattern>'),
  layer = sprintf('<path d="%s" fill="url(#hatch-ID)"/>', under_d)
)

variants$echo <- list(
  "Echo lines", "thin copies of the curve stepping down, fading, above the name",
  defs = '<clipPath id="above-ID"><rect x="0" y="0" width="1000" height="596"/></clipPath>',
  layer = paste0(
    '<g clip-path="url(#above-ID)" fill="none" stroke="#FFFFFF" stroke-linecap="round">',
    paste(sprintf('<path d="%s" stroke-width="6" stroke-opacity="%s" transform="translate(0,%s)"/>',
                  curve_d(), c(0.45, 0.3, 0.18), c(115, 175, 235)), collapse = ""),
    '</g>')
)

variants$grid <- list(
  "Grid", "faint plot gridlines behind the curve",
  defs = "",
  layer = paste0(
    '<g stroke="#FFFFFF" stroke-opacity="0.16" stroke-width="5">',
    paste(sprintf('<path d="M0,%s L1000,%s"/>', seq(240, 560, 80), seq(240, 560, 80)), collapse = ""),
    paste(sprintf('<path d="M%s,0 L%s,600"/>', seq(180, 820, 160), seq(180, 820, 160)), collapse = ""),
    '</g>')
)

variants$contrast <- local({
  d <- c(0.28, 0.78)
  px <- sx(d)
  py <- sy(mu(d))
  list(
    "Contrast", "the curve at two doses, with drop lines and the rise between them",
    defs = "",
    layer = "",
    over = paste0(
      '<g stroke="#FFFFFF" stroke-width="6" stroke-linecap="round" fill="none">',
      sprintf('<path d="M%.1f,%.1f L%.1f,600" stroke-dasharray="1 16" stroke-width="9"/>', px, py, px) |>
        paste(collapse = ""),
      sprintf('<path d="M%.1f,%.1f L%.1f,%.1f L%.1f,%.1f" stroke-opacity="0.8"/>',
              px[1L], py[1L], px[2L], py[1L], px[2L], py[2L]),
      '</g>',
      sprintf('<circle cx="%.1f" cy="%.1f" r="17" fill="%s" stroke="#FFFFFF" stroke-width="8"/>',
              px, py, pal[["fill"]]) |>
        paste(collapse = ""))
  )
})

variants$lower <- list(
  "Lower, flatter curve", "no new element: the curve and band sit lower, closing the gap",
  defs = "", layer = "", box = c(x0 = 90, x1 = 910, y0 = 255, y1 = 612)
)

logo_svg <- function(id, v, px) {
  box <- v$box %or% box0
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath>%s</defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    %s\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '    %s\n',
    '  </g>\n',
    '  <text x="500" y="733" text-anchor="middle" fill="#FFFFFF" ',
    'font-family="\'Jost\'" font-weight="500" font-size="164">adrftools</text>\n',
    '</svg>'),
    px, px, id, hex_pts, gsub("ID", id, v$defs, fixed = TRUE), hex_pts, pal[["border"]],
    pal[["border"]], hex_pts, pal[["fill"]], pal[["fill"]], id, gsub("ID", id, v$layer, fixed = TRUE),
    band_d(box), curve_d(box), v$over %or% "")
}

`%or%` <- function(x, y) if (is.null(x)) y else x

cells <- vapply(names(variants), function(nm) {
  v <- variants[[nm]]
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b><br><small>%s</small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(paste0(nm, "-big"), v, 300L), v[[1L]], v[[2L]],
    logo_svg(paste0(nm, "-mid"), v, 120L), logo_svg(paste0(nm, "-sm"), v, 60L))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: filling the gap, again</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: more ways to fill the space under the curve</h2>\n',
  '<div class="grid">\n', paste(cells, collapse = "\n"), '\n</div>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-fill2.html"), sep = "")

## The chosen design: Jost Medium with the grid, saved as a standalone SVG. It needs
## Jost installed until the text is outlined.
writeLines(logo_svg("adrftools", variants$grid, 1000L),
           file.path(out_dir, "adrftools-jost-grid.svg"))
