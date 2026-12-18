#' Colours of the plots of must
#'
#' The colours that the plots of must use, as a vector, to use them in other
#' figures: six tones in three versions (categorical, darker for lines and
#' points on white, and diverging around white) and a ramp between them.
#'
#' @param type `"categorical"` (default; six tones for groups),
#'   `"metric"` (the same tones, with the light ones darkened so that lines
#'   and points show on white), `"diverging"` (from negative values, red, to
#'   positive ones, blue, through white at zero) or `"sequential"` (from low
#'   values, red, to high ones, blue).
#' @param n Number of colours. Default: the tones of the palette (six, seven
#'   for `"diverging"`); for `"diverging"` and `"sequential"`, any number,
#'   interpolated between them.
#' @param palette `NULL` (default) for the palette in the option
#'   `must.palette` (`"must"` unless set otherwise), `"must"` for the
#'   palette of the package, the name of a palette of
#'   [grDevices::hcl.colors()] (such as `"viridis"`, `"cividis"`,
#'   `"inferno"` or `"Blue-Red 3"`; see [grDevices::hcl.pals()]), a vector
#'   of colours or a function that returns `n` colours. The plots of must
#'   take the same values in their argument `palette`.
#'
#' @return A character vector of colours (named by tone for the palette of
#'   the package, without `n`).
#'
#' @details
#' The palette of the package has six tones: blue (`#1565C0`), teal
#' (`#2CA6A4`), mint (`#7BC8B6`, darkened to `#4FA58F` in the metric
#' version), sand (`wheat`, `#F5DEB3`; `#9C6B12` in the metric version and
#' `wheat2`, `#EED8AE`, in the diverging one), orange (`#E67E22`) and
#' brick red (`firebrick`, `#B22222`). The sequential ramp goes from brick
#' red to blue through the metric tones; the diverging one from brick red
#' (negative) to blue (positive) through white. The dark mint of the metric
#' version is hard to tell from teal, so where both could be groups of one
#' plot the plots use violet (`#6A51A3`), of the same family, instead.
#'
#' In the plots, the null models keep their colour (simple addition blue,
#' multiplicative teal, Bliss independence violet, `#6A51A3`, dominance
#' sand, stress addition orange, concentration addition brick red), the
#' effects of the stressors alone are blue and the interactions orange
#' (over time, each stressor alone keeps its colour: blue, teal, sand,
#' violet and brick red, in the order of the stressors), the classes of
#' [classify_interactions()] go from brick red (negative synergism) to blue
#' (positive synergism), interactions over a surface follow the diverging
#' ramp and power the sequential one. Reference lines are brick red and
#' missing values light grey (`grey92`).
#'
#' To use another palette in every plot of a session, set the option:
#' `options(must.palette = "viridis")`. Another palette replaces all the
#' tones: the null models and classes take colours from it in order, and
#' the ramps run through it. With a vector of colours (or a function), the
#' stressors alone take its first five colours and the interaction the
#' sixth, or, with fewer colours, the stressors take all but the last and the
#' interaction the last, so that the interaction never shares the colour of a
#' stressor alone. A vector that starts with black, such as
#' `grDevices::palette.colors(palette = "Okabe-Ito")`, gives the first
#' stressor the colour of the observed combination: leave black out.
#'
#' @seealso [theme_must()] for the theme of the ggplot2 versions of the
#'   plots.
#' @examples
#' must_palette()
#' must_palette("diverging", n = 11)
#' must_palette("sequential", n = 5, palette = "viridis")
#' graphics::barplot(rep(1, 6), col = must_palette("metric"), border = NA)
#' @export
must_palette <- function(type = "categorical", n = NULL, palette = NULL) {
  check_choice(type, c("categorical", "metric", "diverging", "sequential"))
  check_number(n, lower = 1, allow_null = TRUE)
  if (!is.null(n) && n != round(n)) abort_input("`n` must be a whole number.")
  palette <- resolve_palette(palette)
  if (identical(palette, "must")) {
    tones <- must_tones[[type]]
    if (is.null(n)) return(tones)
    if (type %in% c("categorical", "metric")) {
      if (n > length(tones)) {
        abort_input(sprintf(
          paste("The palette of must has %d tones for groups; for more, use a ramp",
                "(`type = \"sequential\"`) or another palette."), length(tones)
        ))
      }
      return(tones[seq_len(n)])
    }
    return(grDevices::colorRampPalette(unname(tones))(n))
  }
  if (is.null(n)) n <- if (identical(type, "diverging")) 7L else 6L
  palette_colours(palette, n, categorical = type %in% c("categorical", "metric"))
}

# The tones of the palette of the package.
must_tones <- list(
  categorical = c(Blue = "#1565C0", Teal = "#2CA6A4", Mint = "#7BC8B6", Sand = "#F5DEB3",
                  Orange = "#E67E22", Brick = "#B22222"),
  metric = c(Blue = "#1565C0", Teal = "#2CA6A4", Mint = "#4FA58F", Sand = "#9C6B12",
             Orange = "#E67E22", Brick = "#B22222"),
  diverging = c(Brick = "#B22222", Orange = "#E67E22", Sand = "#EED8AE", neutral = "#FFFFFF",
                Mint = "#7BC8B6", Teal = "#2CA6A4", Blue = "#1565C0"),
  sequential = c(Brick = "#B22222", Orange = "#E67E22", Sand = "#9C6B12", Mint = "#4FA58F",
                 Teal = "#2CA6A4", Blue = "#1565C0")
)

# Violet of the same family of colours, for a third group next to blue and
# teal where the dark mint, too close to teal, would not tell them apart.
must_violet <- "#6A51A3"

# The palette in use: the argument, else the option `must.palette`, else
# "must"; checked.
resolve_palette <- function(palette, call = sys.call(-1)) {
  if (is.null(palette)) palette <- getOption("must.palette", "must")
  if (is.function(palette)) return(palette)
  if (!is.character(palette) || length(palette) == 0L || anyNA(palette)) {
    abort_input(paste(
      "`palette` must be \"must\", the name of a palette of grDevices::hcl.colors()",
      "(such as \"viridis\"), a vector of colours or a function of the number of colours."
    ), call = call)
  }
  if (length(palette) == 1L) {
    if (identical(palette, "must")) return(palette)
    if (palette_name(palette) %in% palette_name(grDevices::hcl.pals())) return(palette)
  }
  ok <- vapply(palette, function(col) {
    !inherits(tryCatch(grDevices::col2rgb(col), error = function(e) e), "error")
  }, logical(1))
  if (!all(ok)) {
    abort_input(sprintf(paste(
      "`palette` must be \"must\", the name of a palette of grDevices::hcl.colors() (see",
      "grDevices::hcl.pals()), a vector of colours or a function; %s is none of these."
    ), format_items(quote_items(palette[!ok]))), call = call)
  }
  palette
}

# hcl.colors() matches names ignoring case, spaces, hyphens and underscores.
palette_name <- function(x) tolower(gsub("[-_ ]", "", x))

# `n` colours of a palette other than "must": for groups (`categorical`),
# a sequential palette of hcl.colors() leaves out its lightest end, which
# does not show on white.
palette_colours <- function(palette, n, categorical = FALSE) {
  if (is.function(palette)) {
    out <- palette(n)
    if (!is.character(out) || length(out) != n) {
      abort_input("The function given in `palette` must return `n` colours.")
    }
    return(out)
  }
  if (length(palette) == 1L) {
    sequential <- palette_name(palette) %in% palette_name(grDevices::hcl.pals("sequential"))
    if (categorical && sequential) {
      return(grDevices::hcl.colors(n + 1L, palette)[seq_len(n)])
    }
    return(grDevices::hcl.colors(n, palette))
  }
  if (categorical) {
    return(rep_len(palette, n))
  }
  grDevices::colorRampPalette(palette)(n)
}

# Colours of the stressors alone (up to five, by their place among the
# stressors), of the single effects in general and of the interaction, from a
# palette other than "must". The interaction never takes the colour of a
# stressor: with a palette of hcl.colors(), it is the second of two colours of
# the palette and the stressors take five; with a vector of colours, or the
# colours of a function, it takes the sixth colour (the last, if there are
# fewer) and the stressors the colours before it. Taking the first two and
# the first five would give it the colour of the second stressor.
palette_roles <- function(palette) {
  if (is.character(palette) && length(palette) == 1L &&
      palette_name(palette) %in% palette_name(grDevices::hcl.pals())) {
    pair <- palette_colours(palette, 2L, categorical = TRUE)
    return(list(single = pair[[1L]], interaction = pair[[2L]],
                singles = palette_colours(palette, 5L, categorical = TRUE)))
  }
  colours <- if (is.function(palette)) palette_colours(palette, 6L, categorical = TRUE) else palette
  last <- min(length(colours), 6L)
  singles <- if (last > 1L) rep_len(colours[seq_len(last - 1L)], 5L) else rep_len(colours, 5L)
  list(single = singles[[1L]], interaction = colours[[last]], singles = singles)
}

# Colours of every element of the plots, from the palette in use.
plot_palette <- function(palette = NULL) {
  palette <- resolve_palette(palette, call = sys.call(-1))
  must <- identical(palette, "must")
  base <- list(ink = "#2b2b2a", soft = "#6b6a66", faint = "#9b9a96", na = "grey92",
               model_pch = c(AD = 21, MU = 22, DO = 24, BL = 23, SAM = 25, CA = 21,
                             AD_taxa = 24, MU_taxa = 25),
               single_pch = c(21, 22, 24, 25, 23))
  base$combined <- base$ink
  base$expected <- base$soft
  if (must) {
    tone <- c(must_tones$metric, Violet = must_violet)
    models <- tone[c("Blue", "Teal", "Violet", "Sand", "Orange", "Brick")]
    classes <- c("-S" = tone[["Brick"]], "+A" = tone[["Orange"]], "AD" = "#FFFFFF",
                 "-A" = tone[["Teal"]], "+S" = tone[["Blue"]])
    base$single <- tone[["Blue"]]
    base$interaction <- tone[["Orange"]]
    base$reference <- tone[["Brick"]]
    base$singles <- unname(tone[c("Blue", "Teal", "Sand", "Violet", "Brick")])
    base$diverging <- grDevices::colorRampPalette(unname(must_tones$diverging))
    base$sequential <- grDevices::colorRampPalette(unname(must_tones$sequential))
  } else {
    models <- palette_colours(palette, 6L, categorical = TRUE)
    ramp <- function(n) palette_colours(palette, n)
    five <- ramp(5L)
    classes <- c("-S" = five[[1L]], "+A" = five[[2L]], "AD" = five[[3L]], "-A" = five[[4L]],
                 "+S" = five[[5L]])
    roles <- palette_roles(palette)
    base$single <- roles$single
    base$interaction <- roles$interaction
    base$reference <- base$ink
    base$singles <- roles$singles
    base$diverging <- ramp
    base$sequential <- ramp
  }
  names(models) <- c("AD", "MU", "BL", "DO", "SAM", "CA")
  base$models <- c(models, AD_taxa = models[["AD"]], MU_taxa = models[["MU"]])
  base$classes <- classes
  # On points and lines, no deviation detected is grey rather than the
  # light centre of a diverging palette.
  base$class_points <- c(classes[c("-S", "+A")], "AD" = base$soft, classes[c("-A", "+S")],
                         "n/a" = base$faint, NC = base$faint)
  base
}
