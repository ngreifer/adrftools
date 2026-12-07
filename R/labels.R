# The function that created the effect curve `x`, for messages
.curve_fun <- function(x) {
  if (is_null(.attr(x, ".shift"))) "adrf" else "shift_curve"
}

get_curve_type <- function(x) {
  .curve_type <- .attr(x, ".curve_type")

  if (!is_null(.curve_type)) {
    return(.curve_type)
  }

  if (inherits(x, "adrf_curve")) {
    return("ADRF")
  }

  if (inherits(x, "amef_curve")) {
    return("AMEF")
  }

  NULL
}

# The name of the curve type in printed output and plot titles. A shift curve
# has the curve type of an ADRF (its estimates are mean outcomes), and its
# derivative that of an AMEF, but they are described as shift curves.
.curve_type_label <- function(x, title = FALSE) {
  .curve_type <- get_curve_type(x)

  if (is_null(.attr(x, ".shift"))) {
    return(.curve_type)
  }

  label <- switch(.curve_type,
                  ADRF = "shift curve",
                  AMEF = "shift curve derivative",
                  return(.curve_type))

  if (title) {
    label <- gsub("\\b([a-z])", "\\U\\1", label, perl = TRUE)
  }

  label
}

get_n_by <- function(.contrast = NULL, .by_grid = NULL) {
  if (!is_null(.contrast)) {
    return(length(.contrast))
  }

  if (!is_null(.by_grid)) {
    return(fnrow(.by_grid))
  }

  1L
}

# Column order that turns estimates stored value-major (every subgroup at the
# first treatment value, then every subgroup at the second, ...) into the
# subgroup-major order used for `.est` throughout (every treatment value in the
# first subgroup, then the second, ...)
.value_major_to_by_major <- function(n_values, n_by = 1L) {
  matrix(seq_len(n_values * n_by), nrow = n_by) |>
    t() |>
    as.vector()
}

add_est_labels <- function(res, .contrast, .by_grid, .values = NULL, est_name = NULL) {

  add_values <- !is_null(.values)

  if (!add_values) {
    .values <- NA
  }

  # Apply by_grid and contrast labels if necessary
  if (!is_null(.contrast)) {
    contrast <- factor(rep(.contrast, each = length(.values)),
                       levels = unique(.contrast))

    if (add_values) {
      res[[est_name]] <- rep.int(.values, length(.contrast))
    }

    res <- cbind(contrast = contrast, res)

    # With a model that gives one prediction per category of the outcome,
    # `.by_grid` contains the category of each contrast
    if (!is_null(.by_grid)) {
      res <- cbind(ss(.by_grid, rep(seq_row(.by_grid), each = length(.values))),
                   res)

      rownames(res) <- NULL
    }
  }
  else if (!is_null(.by_grid)) {
    res_names <- names(res)
    val_id <- seq_along(.values)
    by_id <- seq_row(.by_grid)

    res <- res |>
      ftransform(..vi = rep.int(val_id, length(by_id)),
                 ..by_id = rep(by_id, each = length(val_id))) |>
      merge(cbind(.by_grid, ..by_id = by_id),
            by = "..by_id",
            all.x = TRUE, all.y = FALSE,
            sort = FALSE) |>
      roworderv(c("..by_id", "..vi"))

    if (add_values) {
      res[[est_name]] <- .values[res[["..vi"]]]
    }

    res <- ss(res, j = c(names(.by_grid), res_names))
  }
  else if (add_values) {
    res[[est_name]] <- .values
  }

  res
}

.is_pure_adrf <- function(x) {
  inherits(x, "effect_curve") &&
    inherits(x, "adrf_curve") &&
    !inherits(x, "amef_curve") &&
    !inherits(x, "contrast_curve") &&
    !inherits(x, "reference_curve")
}

# Labels of the contrasts of a curve contrast; with a model that gives one
# prediction per category of the outcome, each contrast is labeled with its
# category, which is the only column of `.by_grid`
.contrast_labels <- function(.contrast, .by_grid = NULL) {
  if (is_null(.by_grid)) {
    return(.contrast)
  }

  sprintf("%s: %s", .by_grid[[1L]], .contrast)
}

get_by_grid_labels <- function(.by_grid, sep = ", ") {
  do.call(function(...) paste(..., sep = sep),
          lapply(names(.by_grid), function(i) {
            sprintf("%s = %s",
                    i,
                    add_quotes(.by_grid[[i]], is.character(.by_grid[[i]]) || is.factor(.by_grid[[i]])))
          }))
}

.print_estimate_table <- function(x, digits, topn, main = NULL, help.fn = NULL, bar = TRUE, rownames = FALSE, ...) {
  nr <- fnrow(x)

  if (nr > 2 * topn + 1L) {
    head_ind <- seq_len(topn)
    tail_ind <- nr - rev(head_ind) + 1L
  }
  else {
    head_ind <- seq_len(nr)
    tail_ind <- integer()
  }

  if ("p.value" %in% colnames(x)) {
    x[["p.value"]] <- .format_p_value(x[["p.value"]],
                                      digits = digits)
  }

  if (is_null(head_ind)) {
    tmp <- utils::capture.output({
      ss(x, 1L) |>
        round_df_char(digits = digits, na_vals = ".") |>
        print.data.frame(row.names = rownames,
                         ...)
    })

    out <- character(0L)
  }
  else {
    colnames(x) <- vapply(colnames(x),
                          function(nm)
                            switch(nm,
                                   term = "Term",
                                   comparison = "Comparison",
                                   contrast = "Contrast",
                                   estimate = "Estimate",
                                   std.error = "Std. Error",
                                   conf.low = "CI Low",
                                   conf.high = "CI High",
                                   p.value = "P-value",
                                   Chisq = "\u03C7\u00B2",
                                   nm),
                          character(1L))

    x <- ss(x, c(head_ind, tail_ind))

    for (i in which(vapply(x, is.numeric, logical(1L)))) {
      x[[i]] <- zapsmall(x[[i]], digits = digits)
    }

    tmp <- utils::capture.output({
      x |>
        round_df_char(digits = digits, na_vals = ".") |>
        print.data.frame(row.names = rownames,
                         ...)
    })

    out <- tmp[seq_along(c(1L, head_ind))]
  }

  to_it <- NULL

  if (nr > 2L * topn + 1) {
    msg <- {
      if (is_null(help.fn))
        sprintf("--- %s rows omitted. ---",
                nr - 2L * topn)
      else
        sprintf("--- %s rows omitted. See ?%s ---",
                nr - 2L * topn, help.fn)
    }

    to_it <- length(out) + 1L

    out <- c(out, center_just(msg, wrt = tmp))

    if (!is_null(tail_ind)) {
      out <- c(out, tmp[-seq_along(c(1L, head_ind))])
    }
  }

  nc <- max(nchar(out))

  if (!is_null(to_it)) {
    out[to_it] <- .it(out[to_it])
  }

  if (!is_null(main)) {
    #Add title
    out <- c(center_just(main, wrt = space(nc)),
             txtbar(nc),
             out)
  }

  #Add bar
  if (bar) {
    out <- c(out, txtbar(nc))
  }

  cli::cat_line(out)

  invisible(out)
}

.format_p_value <- function(p, digits = 4L) {
  p_text <- alloc(NA_character_, length(p))

  min_p <- .1^digits

  nas <- is.na(p)

  p_above <- !nas & p >= min_p
  p_below <- !nas & p < min_p

  if (any(p_above)) {
    p_text[p_above] <- formatC(p[p_above], digits = digits, format = "f")
  }

  if (any(p_below)) {
    p_text[p_below] <- paste("<", formatC(min_p,
                                          digits = digits,
                                          format = "f"))
  }

  p_text
}
