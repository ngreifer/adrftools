## Final logo. Takes the chosen design, _dev/logo/adrftools-jost-grid.svg (written by
## make_fill2.R), replaces the live "adrftools" text with its outlines in Jost Medium,
## so the logo no longer needs the font, and writes man/figures/logo.svg and a
## 1000 x 1000 man/figures/logo.png, the size the sibling packages use.
##
## The letter positions are the ones the browser laid the text out at (font-size 164,
## centered on x = 500, baseline 733), read with SVGTextElement.getStartPositionOfChar(),
## so the outlines sit exactly where the text was, kerning included.
##
## Run from the package root: Rscript _dev/logo/make_logo.R

src <- "_dev/logo/adrftools-jost-grid.svg"
out_svg <- "man/figures/logo.svg"
out_png <- "man/figures/logo.png"

word <- "adrftools"
size <- 164
baseline <- 733
starts <- c(184.987, 267.669, 364.232, 424.987, 475.716, 520.195, 612.591, 705.013, 745.404)

jost <- systemfonts::match_fonts("Jost", weight = "medium")
if (!grepl("Jost", jost$path, fixed = TRUE)) {
  stop("Jost is not installed; install it in ~/Library/Fonts first")
}
medium <- systemfonts::font_variation(weight = 500)

chars <- strsplit(word, "", fixed = TRUE)[[1L]]
info <- systemfonts::glyph_info(chars, path = jost$path, index = jost$index, size = size,
                                variation = medium)

## One closed subpath per contour. Outline y runs up from the baseline; SVG y runs down.
## TrueType contours wind in opposite directions for counters, so the default nonzero
## fill rule leaves the holes in "a", "d", "o" open.
glyph_d <- function(i) {
  o <- systemfonts::glyph_outline(info$index[i], path = jost$path, index = jost$index,
                                  size = size, tolerance = 0.05, variation = medium)
  x <- starts[i] + o$x
  y <- baseline - o$y
  split(seq_len(nrow(o)), o$contour) |>
    vapply(function(k) {
      paste0("M", paste(sprintf("%.2f,%.2f", x[k], y[k]), collapse = " L"), " Z")
    }, character(1L)) |>
    paste(collapse = " ")
}

name_d <- vapply(seq_along(chars), glyph_d, character(1L)) |>
  paste(collapse = " ")

svg <- readLines(src) |>
  paste(collapse = "\n")

text_re <- "<text [^>]*>adrftools</text>"
if (lengths(regmatches(svg, gregexpr(text_re, svg))) != 1L) {
  stop("expected exactly one <text> element in ", src)
}

svg <- sub(text_re, sprintf('<path d="%s" fill="#FFFFFF"/>', name_d), svg)

writeLines(svg, out_svg)
rsvg::rsvg_png(out_svg, out_png, width = 1000, height = 1000)
