## Round 7: "Gen X soft club" takes on the one-line layout. The hexagon and the rising
## curve with its band stay; the colors, surfaces and lettering move to the late-1990s
## and early-2000s look: frosted aqua and translucent plastic, chrome rims, glossy
## highlights, glows, bubbles, pearlescent pastels, thin wide-tracked lowercase type
## and small technical labels. Writes gallery-softclub.html.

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

## Points on the curve, for the node markers in the pearl design.
nodes <- to_svg(c(0.2, 0.42, 0.64, 0.86), mu(c(0.2, 0.42, 0.64, 0.86)))

## Translucent bubbles: a faint body, a brighter rim and a small highlight.
bubbles <- function(id, spec) {
  vapply(seq_len(nrow(spec)), function(i) {
    x <- spec[i, 1L]
    y <- spec[i, 2L]
    r <- spec[i, 3L]
    sprintf(paste0(
      '<circle cx="%.0f" cy="%.0f" r="%.0f" fill="url(#bub-%s)" stroke="#FFFFFF" ',
      'stroke-opacity="0.55" stroke-width="%.1f"/>',
      '<ellipse cx="%.0f" cy="%.0f" rx="%.1f" ry="%.1f" fill="#FFFFFF" fill-opacity="0.8" ',
      'transform="rotate(-35 %.0f %.0f)"/>'),
      x, y, r, id, max(1.5, r / 14), x - 0.38 * r, y - 0.4 * r, 0.28 * r, 0.14 * r,
      x - 0.38 * r, y - 0.4 * r)
  }, character(1L)) |>
    paste(collapse = "\n    ")
}

## Pieces every design shares. Each design's SVG uses the tokens HEX, CURVE, BAND and
## ID, which are filled in below, so the gradients and filters of one logo do not
## collide with another's on the same page.
chrome_rim <- r"---(
    <linearGradient id="rim-ID" x1="0" y1="0" x2="0.35" y2="1">
      <stop offset="0" stop-color="#FFFFFF"/>
      <stop offset="0.3" stop-color="#D3DCE3"/>
      <stop offset="0.48" stop-color="#8E9FAE"/>
      <stop offset="0.55" stop-color="#F4F7F9"/>
      <stop offset="0.8" stop-color="#B7C3CD"/>
      <stop offset="1" stop-color="#E8EDF1"/>
    </linearGradient>)---"

gloss <- r"---(
    <linearGradient id="gloss-ID" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#FFFFFF" stop-opacity="0.5"/>
      <stop offset="1" stop-color="#FFFFFF" stop-opacity="0"/>
    </linearGradient>)---"

glow <- r"---(
    <filter id="glow-ID" x="-20%" y="-40%" width="140%" height="180%">
      <feGaussianBlur in="SourceAlpha" stdDeviation="GLOWSD" result="b"/>
      <feFlood flood-color="GLOWCOL" flood-opacity="GLOWOP"/>
      <feComposite in2="b" operator="in" result="g"/>
      <feMerge><feMergeNode in="g"/><feMergeNode in="SourceGraphic"/></feMerge>
    </filter>)---"

hex_base <- function(rim, fill) {
  sprintf(paste0(
    '  <polygon points="HEX" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="HEX" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>'),
    rim, rim, fill, fill)
}

## The rounded top-left gloss of a translucent plastic shell.
gloss_shape <- '<path d="M60,330 C160,170 330,95 500,92 C700,95 860,200 940,330 C760,300 620,330 500,360 C350,390 200,380 60,330 Z" fill="url(#gloss-ID)"/>'

designs <- list()

designs$aqua <- list(
  title = "Frosted aqua",
  note = "Aqua gradient, chrome rim, glossy top, glowing curve; Jost Light, tracked",
  width = 600,
  svg = paste0(r"---(
  <defs>
    <clipPath id="hex-ID"><polygon points="HEX"/></clipPath>)---", chrome_rim, gloss,
  sub("GLOWOP", "0.85", sub("GLOWCOL", "#FFFFFF", sub("GLOWSD", "9", glow))),
  gsub("glow-ID", "tglow-ID", sub("GLOWOP", "0.55", sub("GLOWCOL", "#0E6E9C", sub("GLOWSD", "5", glow)))),
  r"---(
    <linearGradient id="fill-ID" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#B9ECF6"/>
      <stop offset="0.45" stop-color="#76CDE6"/>
      <stop offset="1" stop-color="#2E97CE"/>
    </linearGradient>
  </defs>
)---", hex_base("url(#rim-ID)", "url(#fill-ID)"), r"---(
  <g clip-path="url(#hex-ID)">
    <path d="BAND" fill="#FFFFFF" fill-opacity="0.4"/>
    <path d="CURVE" fill="none" stroke="#FFFFFF" stroke-width="13" stroke-linecap="round" filter="url(#glow-ID)"/>
    GLOSS
  </g>
  <text class="name" x="500" y="740" text-anchor="middle" fill="#FFFFFF" font-family="'Jost'"
    font-weight="300" letter-spacing="0.06em" font-size="120" filter="url(#tglow-ID)">adrftools</text>)---")
)

designs$chrome <- list(
  title = "Chrome and lime",
  note = "Silver plastic, lime-to-aqua curve, technical label; Krungthep",
  width = 560,
  svg = paste0(r"---(
  <defs>
    <clipPath id="hex-ID"><polygon points="HEX"/></clipPath>)---", chrome_rim, gloss,
  sub("GLOWOP", "0.7", sub("GLOWCOL", "#B6F25A", sub("GLOWSD", "8", glow))),
  r"---(
    <radialGradient id="fill-ID" cx="0.45" cy="0.38" r="0.75">
      <stop offset="0" stop-color="#FFFFFF"/>
      <stop offset="0.55" stop-color="#E1E9EE"/>
      <stop offset="1" stop-color="#AFC1CE"/>
    </radialGradient>
    <linearGradient id="line-ID" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0" stop-color="#8FDB34"/>
      <stop offset="1" stop-color="#1FB0D8"/>
    </linearGradient>
  </defs>
)---", hex_base("url(#rim-ID)", "url(#fill-ID)"), r"---(
  <g clip-path="url(#hex-ID)">
    <path d="BAND" fill="#3FB8DA" fill-opacity="0.38"/>
    <path d="CURVE" fill="none" stroke="url(#line-ID)" stroke-width="14" stroke-linecap="round" filter="url(#glow-ID)"/>
    GLOSS
  </g>
  <text class="name" x="500" y="730" text-anchor="middle" fill="#3A5163" font-family="Krungthep"
    font-size="120">adrftools</text>
  <text x="500" y="800" text-anchor="middle" fill="#3A5163" fill-opacity="0.65" font-family="'Helvetica Neue'"
    font-weight="400" font-size="25" letter-spacing="0.42em">DOSE · RESPONSE</text>)---")
)

designs$bubbles <- list(
  title = "Deep water",
  note = "Teal depth gradient, bubbles, glowing curve; Helvetica Neue Light, tracked",
  width = 600,
  svg = paste0(r"---(
  <defs>
    <clipPath id="hex-ID"><polygon points="HEX"/></clipPath>)---", chrome_rim, gloss,
  sub("GLOWOP", "0.9", sub("GLOWCOL", "#9FF3FF", sub("GLOWSD", "10", glow))),
  gsub("glow-ID", "tglow-ID", sub("GLOWOP", "0.8", sub("GLOWCOL", "#7FEAFF", sub("GLOWSD", "7", glow)))),
  r"---(
    <linearGradient id="fill-ID" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#3CC3D6"/>
      <stop offset="0.55" stop-color="#1584A8"/>
      <stop offset="1" stop-color="#0A4C72"/>
    </linearGradient>
    <radialGradient id="bub-ID" cx="0.5" cy="0.5" r="0.5">
      <stop offset="0.6" stop-color="#FFFFFF" stop-opacity="0.04"/>
      <stop offset="1" stop-color="#FFFFFF" stop-opacity="0.35"/>
    </radialGradient>
  </defs>
)---", hex_base("url(#rim-ID)", "url(#fill-ID)"), r"---(
  <g clip-path="url(#hex-ID)">
    BUBBLES
    <path d="BAND" fill="#FFFFFF" fill-opacity="0.3"/>
    <path d="CURVE" fill="none" stroke="#FFFFFF" stroke-width="12" stroke-linecap="round" filter="url(#glow-ID)"/>
    GLOSS
  </g>
  <text class="name" x="500" y="740" text-anchor="middle" fill="#FFFFFF" font-family="'Helvetica Neue'"
    font-weight="300" letter-spacing="0.05em" font-size="120" filter="url(#tglow-ID)">adrftools</text>)---")
)

designs$pearl <- list(
  title = "Pearl",
  note = "Pearlescent pastels, chrome-tube curve with nodes; Geist Mono Light, tracked",
  width = 600,
  svg = paste0(r"---(
  <defs>
    <clipPath id="hex-ID"><polygon points="HEX"/></clipPath>)---", gloss, r"---(
    <linearGradient id="rim-ID" x1="0" y1="0" x2="1" y2="1">
      <stop offset="0" stop-color="#FFFFFF"/>
      <stop offset="0.35" stop-color="#E6DDF3"/>
      <stop offset="0.65" stop-color="#D6F1EE"/>
      <stop offset="1" stop-color="#F3F7FB"/>
    </linearGradient>
    <linearGradient id="fill-ID" x1="0.1" y1="0" x2="0.9" y2="1">
      <stop offset="0" stop-color="#F7E4F3"/>
      <stop offset="0.35" stop-color="#DDE3FB"/>
      <stop offset="0.7" stop-color="#CDF2F0"/>
      <stop offset="1" stop-color="#E7F7C9"/>
    </linearGradient>
    <linearGradient id="tube-ID" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#9AAED0"/>
      <stop offset="1" stop-color="#5F7BA8"/>
    </linearGradient>
  </defs>
)---", hex_base("url(#rim-ID)", "url(#fill-ID)"), r"---(
  <g clip-path="url(#hex-ID)">
    <path d="BAND" fill="#7AA9E2" fill-opacity="0.45"/>
    <path d="CURVE" fill="none" stroke="url(#tube-ID)" stroke-width="16" stroke-linecap="round"/>
    <path d="CURVE" fill="none" stroke="#FFFFFF" stroke-opacity="0.85" stroke-width="4" stroke-linecap="round" transform="translate(0,-3)"/>
    NODES
    GLOSS
  </g>
  <text class="name" x="500" y="735" text-anchor="middle" fill="#5A6C92" font-family="'Geist Mono'"
    font-weight="300" letter-spacing="0.02em" font-size="120">adrftools</text>)---")
)

designs$grid <- list(
  title = "Aqua lime grid",
  note = "Aqua-to-lime wash, faint grid, white curve; Sora Light, tracked",
  width = 600,
  svg = paste0(r"---(
  <defs>
    <clipPath id="hex-ID"><polygon points="HEX"/></clipPath>)---", chrome_rim, gloss,
  sub("GLOWOP", "0.8", sub("GLOWCOL", "#FFFFFF", sub("GLOWSD", "8", glow))),
  r"---(
    <linearGradient id="fill-ID" x1="0" y1="0" x2="0.3" y2="1">
      <stop offset="0" stop-color="#5FCCE3"/>
      <stop offset="0.6" stop-color="#8ADBBE"/>
      <stop offset="1" stop-color="#C9EF8E"/>
    </linearGradient>
    <pattern id="grid-ID" width="50" height="50" patternUnits="userSpaceOnUse">
      <path d="M50,0 L0,0 L0,50" fill="none" stroke="#FFFFFF" stroke-opacity="0.55" stroke-width="2"/>
    </pattern>
  </defs>
)---", hex_base("url(#rim-ID)", "url(#fill-ID)"), r"---(
  <g clip-path="url(#hex-ID)">
    <rect x="0" y="0" width="1000" height="1000" fill="url(#grid-ID)"/>
    <path d="BAND" fill="#FFFFFF" fill-opacity="0.5"/>
    <path d="CURVE" fill="none" stroke="#FFFFFF" stroke-width="13" stroke-linecap="round" filter="url(#glow-ID)"/>
    GLOSS
  </g>
  <text class="name" x="500" y="738" text-anchor="middle" fill="#1D6C78" font-family="'Sora'"
    font-weight="300" letter-spacing="0.04em" font-size="120">adrftools</text>)---")
)

bubble_spec <- rbind(c(170, 370, 26), c(235, 300, 14), c(780, 520, 34), c(850, 440, 16),
                     c(690, 600, 12), c(330, 610, 18), c(600, 250, 10), c(400, 200, 22))

node_marks <- paste(sprintf(paste0(
  '<circle cx="%.1f" cy="%.1f" r="15" fill="#FFFFFF" stroke="#5F7BA8" stroke-width="5"/>'),
  nodes[, 1L], nodes[, 2L]), collapse = "\n    ")

fill_tokens <- function(svg, id) {
  svg |>
    gsub(pattern = "GLOSS", replacement = gloss_shape, fixed = TRUE) |>
    gsub(pattern = "BUBBLES", replacement = bubbles("ID", bubble_spec), fixed = TRUE) |>
    gsub(pattern = "NODES", replacement = node_marks, fixed = TRUE) |>
    gsub(pattern = "HEX", replacement = hex_pts, fixed = TRUE) |>
    gsub(pattern = "CURVE", replacement = curve_d, fixed = TRUE) |>
    gsub(pattern = "BAND", replacement = band_d, fixed = TRUE) |>
    gsub(pattern = "ID", replacement = id, fixed = TRUE)
}

logo_svg <- function(d, id, px) {
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d" data-width="%s">%s\n</svg>',
          px, px, d$width, fill_tokens(d$svg, id))
}

cells <- vapply(names(designs), function(nm) {
  d <- designs[[nm]]
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b><br><small>%s</small><br>',
    '<small class="size"></small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(d, paste0(nm, "-big"), 300L), d$title, d$note,
    logo_svg(d, paste0(nm, "-mid"), 120L), logo_svg(d, paste0(nm, "-sm"), 60L))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: soft club</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:60px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: Gen X soft club</h2>\n',
  '<div class="grid">\n', paste(cells, collapse = "\n"), '\n</div>',
  '\n<script>\n',
  '// Fit each name to its design\'s width once the fonts are in.\n',
  'Promise.all(["300 120px \'Jost\'", "300 120px \'Geist Mono\'", "300 120px \'Sora\'"]\n',
  '  .map(f => document.fonts.load(f))).then(() => document.fonts.ready).then(() => {\n',
  '  for (const t of document.querySelectorAll("text.name")) {\n',
  '    const w = +t.ownerSVGElement.dataset.width;\n',
  '    const s = Math.min(200, 120 * w / t.getBBox().width);\n',
  '    t.setAttribute("font-size", s.toFixed(0));\n',
  '    const f = t.closest("figure");\n',
  '    if (f) f.querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-softclub.html"), sep = "")
