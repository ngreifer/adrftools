## Round 8: soft club designs taken from a reference cover (a "Gen X / ambient lounge"
## CD sleeve). Its palette: icy pale cyan, a hazy white fog, deep cyan, and a slate
## periwinkle bar carrying the title, with white hairline rules and frames. Its type:
## a thin, wide, squarish lowercase title, small extended italic caps, and plain small
## caps. The hexagon and the rising curve with its band stay. Three compositions; the
## first is set in four fonts. Writes gallery-cover.html; the fonts are installed in ~/Library/Fonts.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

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

## Colors read off the reference.
col <- c(ice = "#E6F4F7", haze = "#A9DCEA", cyan = "#5FBFD9", deep = "#1E8DB8",
         peri = "#8C9AC9", peri_dk = "#6C7BB2", peri_lt = "#C6CEEC")

## Fonts: CSS family, weight and stretch for the name.
fonts <- list(
  saira = list("'Saira'", 200, "125%", "Saira Expanded ExtraLight"),
  oxanium = list("'Oxanium'", 200, "100%", "Oxanium ExtraLight"),
  exo = list("'Exo 2'", 200, "100%", "Exo 2 ExtraLight"),
  michroma = list("'Michroma'", 400, "100%", "Michroma")
)

name_text <- function(f, fill, cy) {
  sprintf(paste0(
    '<text class="name" x="500" y="730" data-cy="%s" text-anchor="middle" fill="%s" ',
    'font-family="%s" font-weight="%s" font-stretch="%s" letter-spacing="0.02em" ',
    'font-size="120">adrftools</text>'),
    cy, fill, f[[1L]], f[[2L]], f[[3L]])
}

glow <- function(id, sd, color, op) {
  sprintf(paste0(
    '<filter id="%s" x="-20%%" y="-40%%" width="140%%" height="180%%">',
    '<feGaussianBlur in="SourceAlpha" stdDeviation="%s" result="b"/>',
    '<feFlood flood-color="%s" flood-opacity="%s"/><feComposite in2="b" operator="in" result="g"/>',
    '<feMerge><feMergeNode in="g"/><feMergeNode in="SourceGraphic"/></feMerge></filter>'),
    id, sd, color, op)
}

grad <- function(id, stops, x2 = 0, y2 = 1) {
  sprintf('<linearGradient id="%s" x1="0" y1="0" x2="%s" y2="%s">%s</linearGradient>',
          id, x2, y2,
          paste(sprintf('<stop offset="%s" stop-color="%s"%s/>', stops[[1L]], stops[[2L]],
                        if (length(stops) > 2L) sprintf(' stop-opacity="%s"', stops[[3L]]) else ""),
                collapse = ""))
}

hex_base <- function(id, rim) {
  sprintf(paste0(
    '<polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '<polygon points="%s" fill="url(#fill-%s)" stroke="url(#fill-%s)" stroke-width="8" stroke-linejoin="round"/>'),
    hex_pts, rim, rim, hex_pts, id, id)
}

## Thin white "viewfinder" frames, a dotted rule and a crosshair, as on the sleeve.
hud <- function(color = "#FFFFFF", op = 0.85) {
  sprintf(paste0(
    '<g fill="none" stroke="%s" stroke-opacity="%s" stroke-width="3">',
    '<rect x="585" y="165" width="215" height="185"/>',
    '<rect x="610" y="190" width="215" height="185" stroke-opacity="%s"/>',
    '<path d="M150,300 L470,300" stroke-dasharray="2 9" stroke-linecap="round" stroke-width="4"/>',
    '<path d="M330,185 l0,30 M315,200 l30,0"/></g>'),
    color, op, op * 0.5)
}

## Composition A: the sleeve itself. Icy haze above, fog, a periwinkle title bar with
## hairline rules, a small extended italic label and a plain caps line below.
comp_cover <- function(id, f) {
  paste0(
    '<defs><clipPath id="hex-', id, '"><polygon points="', hex_pts, '"/></clipPath>',
    grad(paste0("fill-", id), list(c(0, 0.4, 0.62, 1), c("#C9DDF1", col[["haze"]], col[["ice"]], col[["ice"]]))),
    grad(paste0("fog-", id), list(c(0, 1), c("#FFFFFF", "#FFFFFF"), c(0, 0.85))),
    grad(paste0("bar-", id), list(c(0, 1), c("#9AA7D6", "#7D8BC0"))),
    glow(paste0("glow-", id), 8, "#FFFFFF", 0.9),
    '</defs>\n', hex_base(id, col[["peri_lt"]]), '\n',
    '<g clip-path="url(#hex-', id, ')">',
    hud(),
    '<path d="', band_d, '" fill="#FFFFFF" fill-opacity="0.42"/>',
    '<path d="', curve_d, '" fill="none" stroke="#FFFFFF" stroke-width="12" stroke-linecap="round" filter="url(#glow-', id, ')"/>',
    '<rect x="0" y="470" width="1000" height="140" fill="url(#fog-', id, ')"/>',
    '<rect x="0" y="618" width="1000" height="150" fill="url(#bar-', id, ')"/>',
    '<path d="M0,610 L1000,610 M0,776 L1000,776" stroke="#FFFFFF" stroke-width="3"/>',
    '</g>\n',
    '<text x="200" y="278" fill="#FFFFFF" stroke="', col[["peri_dk"]], '" stroke-width="2.5" paint-order="stroke" ',
    'font-family="\'Michroma\'" font-size="24" letter-spacing="0.08em" transform="skewX(-14) translate(69,0)">',
    'DOSE-RESPONSE</text>\n',
    name_text(f, "#FFFFFF", 693), '\n',
    '<text x="500" y="822" text-anchor="middle" fill="', col[["peri_dk"]], '" font-family="\'Helvetica Neue\'" ',
    'font-weight="700" font-size="20" letter-spacing="0.14em">CONTINUOUS TREATMENTS</text>')
}

## Composition B: deep cyan above fading into white fog, the name in periwinkle between
## hairline rules.
comp_fog <- function(id, f) {
  paste0(
    '<defs><clipPath id="hex-', id, '"><polygon points="', hex_pts, '"/></clipPath>',
    grad(paste0("fill-", id), list(c(0, 0.3, 0.6, 0.78, 1),
                                    c(col[["deep"]], col[["cyan"]], col[["haze"]], "#F2FAFB", "#F7FBFC"))),
    glow(paste0("glow-", id), 9, "#CFF6FF", 0.9),
    '</defs>\n', hex_base(id, col[["peri_lt"]]), '\n',
    '<g clip-path="url(#hex-', id, ')">',
    hud(op = 0.6),
    '<path d="', band_d, '" fill="#FFFFFF" fill-opacity="0.35"/>',
    '<path d="', curve_d, '" fill="none" stroke="#FFFFFF" stroke-width="12" stroke-linecap="round" filter="url(#glow-', id, ')"/>',
    '<path d="M120,628 L880,628 M120,770 L880,770" stroke="', col[["peri"]], '" stroke-width="3"/>',
    '</g>\n',
    name_text(f, col[["peri_dk"]], 700), '\n',
    '<text x="500" y="820" text-anchor="middle" fill="', col[["deep"]], '" font-family="\'Michroma\'" ',
    'font-size="19" letter-spacing="0.12em">DOSE-RESPONSE</text>')
}

## Composition C: a periwinkle field, pale cyan band, white name.
comp_peri <- function(id, f) {
  paste0(
    '<defs><clipPath id="hex-', id, '"><polygon points="', hex_pts, '"/></clipPath>',
    grad(paste0("fill-", id), list(c(0, 0.55, 1), c("#A9B5E0", col[["peri"]], "#7383BB"))),
    glow(paste0("glow-", id), 8, "#E0FBFF", 0.8),
    '</defs>\n', hex_base(id, col[["peri_lt"]]), '\n',
    '<g clip-path="url(#hex-', id, ')">',
    hud(op = 0.7),
    '<path d="', band_d, '" fill="#C8F1F7" fill-opacity="0.5"/>',
    '<path d="', curve_d, '" fill="none" stroke="#FFFFFF" stroke-width="12" stroke-linecap="round" filter="url(#glow-', id, ')"/>',
    '</g>\n',
    name_text(f, "#FFFFFF", 693), '\n',
    '<text x="500" y="805" text-anchor="middle" fill="#D8F6FB" font-family="\'Michroma\'" ',
    'font-size="19" letter-spacing="0.12em" transform="skewX(-14) translate(200,0)">DOSE-RESPONSE</text>')
}

variants <- list(
  list("cover-saira", comp_cover, "saira", "Sleeve", "title bar"),
  list("cover-oxanium", comp_cover, "oxanium", "Sleeve", "title bar"),
  list("cover-exo", comp_cover, "exo", "Sleeve", "title bar"),
  list("cover-michroma", comp_cover, "michroma", "Sleeve", "title bar"),
  list("fog-saira", comp_fog, "saira", "Fog", "deep cyan into white haze"),
  list("peri-saira", comp_peri, "saira", "Periwinkle", "periwinkle field")
)

logo_svg <- function(v, suffix, px) {
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d">\n%s\n</svg>',
          px, px, v[[2L]](paste0(v[[1L]], suffix), fonts[[v[[3L]]]]))
}

cells <- vapply(variants, function(v) {
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b>: %s<br><small>%s</small><br>',
    '<small class="size"></small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(v, "-big", 300L), v[[4L]], v[[5L]], fonts[[v[[3L]]]][[4L]],
    logo_svg(v, "-mid", 120L), logo_svg(v, "-sm", 60L))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: sleeve</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: from the ambient lounge sleeve</h2>\n',
  '<div class="grid">\n', paste(cells, collapse = "\n"), '\n</div>',
  '\n<script>\n',
  '// Fit each name to 600 units, then center its lowercase ascender block on data-cy.\n',
  'const faces = ["200 120px \'Saira\'", "200 120px \'Oxanium\'", "200 120px \'Exo 2\'", "400 120px \'Michroma\'"];\n',
  'Promise.all(faces.map(f => document.fonts.load(f))).then(() => document.fonts.ready).then(() => {\n',
  '  for (const t of document.querySelectorAll("text.name")) {\n',
  '    const s = Math.min(150, 120 * 600 / t.getBBox().width);\n',
  '    t.setAttribute("font-size", s.toFixed(0));\n',
  '    t.setAttribute("y", (+t.dataset.cy + 0.36 * s).toFixed(0));\n',
  '    const f = t.closest("figure");\n',
  '    if (f) f.querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-cover.html"), sep = "")
