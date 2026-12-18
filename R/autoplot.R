#' A ggplot2 theme for the plots of must
#'
#' The theme of the ggplot2 versions of the plots of must (the methods of
#' [ggplot2::autoplot()]): [ggplot2::theme_classic()] with the panel boxed
#' by the axes on its four sides (ticks without labels at the top and
#' right), strips in light grey with a black border and bold text outside
#' the axes, and the legend at the bottom. Add it to any ggplot to match the
#' figures of must.
#'
#' @param base_size Base font size, in points. Default 10.
#' @param base_family Base font family. Default `""` (the device's).
#' @param box `TRUE` (default) to draw the axes on the four sides of the
#'   panel. It adds secondary axes to the plot (`guides(x.sec, y.sec)`), so
#'   leave it `FALSE` for plots with secondary axes of their own.
#'
#' @return A list of ggplot2 components (the theme and, with `box = TRUE`,
#'   the guides of the secondary axes), to add to a plot with `+`.
#'
#' @seealso [must_palette()] for the colours.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
#'   geom_point() +
#'   scale_colour_manual(values = unname(must_palette("metric", n = 3))) +
#'   theme_must()
#' @export
theme_must <- function(base_size = 10, base_family = "", box = TRUE) {
  check_installed("ggplot2", "use theme_must()", version = "3.5.0")
  check_number(base_size, lower = 1)
  if (!is.character(base_family) || length(base_family) != 1L || is.na(base_family)) {
    abort_input("`base_family` must be a single string (\"\" for the device's font).")
  }
  check_flag(box)
  ink <- "#2b2b2a"
  theme <- ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = ink),
      axis.text.x.top = ggplot2::element_blank(),
      axis.text.y.right = ggplot2::element_blank(),
      axis.title.x.top = ggplot2::element_blank(),
      axis.title.y.right = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = "black",
                                               linewidth = 0.6),
      strip.text = ggplot2::element_text(face = "bold", colour = "black"),
      strip.placement = "outside",
      legend.position = "bottom",
      legend.box = "vertical",
      legend.spacing.y = ggplot2::unit(2, "pt"),
      legend.margin = ggplot2::margin(2, 2, 2, 2),
      legend.key = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.1)),
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(colour = "#6b6a66", size = ggplot2::rel(0.85)),
      plot.caption = ggplot2::element_text(colour = "#6b6a66", size = ggplot2::rel(0.75),
                                           hjust = 0)
    )
  if (!box) {
    return(list(theme))
  }
  list(theme, ggplot2::guides(x.sec = ggplot2::guide_axis(), y.sec = ggplot2::guide_axis()))
}

# Aesthetics from column names (strings), so that the code names no columns
# as variables: gg_aes(x = "estimate", colour = "component").
gg_aes <- function(...) {
  args <- lapply(list(...), function(v) if (is.character(v)) as.name(v) else v)
  do.call(ggplot2::aes, args)
}

# Kind of point of each estimate: tested (adjusted p below or above alpha),
# without p-value, or from a combination with only zeros. The labels are
# ASCII, as in plot(): the greater-than-or-equal sign is not in the encoding
# of the pdf() device, which replaces it (with a warning) when the plot is
# saved as PDF.
gg_test <- function(p, status, alpha) {
  out <- ifelse(is.na(p), "p not available",
                ifelse(p < alpha, sprintf("adjusted p < %s", format(alpha)),
                       sprintf("adjusted p >= %s", format(alpha))))
  out[status %in% "boundary"] <- "only zeros: no interval"
  factor(out, levels = c(sprintf("adjusted p < %s", format(alpha)),
                         sprintf("adjusted p >= %s", format(alpha)),
                         "p not available", "only zeros: no interval"))
}

# Colour legend first, then the shapes of the tests.
gg_legend_order <- function() {
  ggplot2::guides(colour = ggplot2::guide_legend(order = 1L, byrow = TRUE),
                  shape = ggplot2::guide_legend(order = 2L))
}

gg_test_shapes <- function(alpha) {
  stats::setNames(c(16, 1, 5, 17),
                  c(sprintf("adjusted p < %s", format(alpha)),
                    sprintf("adjusted p >= %s", format(alpha)), "p not available",
                    "only zeros: no interval"))
}

# Kind of point of each interaction: its verdict when an equivalence margin
# was declared (as in plot.must_interactions(): filled when a deviation is
# detected, square when it lies within the margin), the test otherwise.
gg_point_kind <- function(rows, alpha) {
  test <- gg_test(rows$p_adjusted, rows$status, alpha)
  verdict <- if (is.null(rows$verdict)) rep(NA_character_, nrow(rows)) else rows$verdict
  has <- !is.na(verdict) & !rows$status %in% "boundary"
  out <- as.character(test)
  out[has] <- unname(verdict_labels[verdict[has]])
  factor(out, levels = c(unname(verdict_labels), levels(test)))
}

gg_kind_shapes <- function(alpha) {
  c(stats::setNames(c(16, 15, 0, 1), unname(verdict_labels)), gg_test_shapes(alpha))
}

# The equivalence margin as a shaded band behind the points of a plot on the
# relative scale.
gg_margin_band <- function(margin, pal) {
  if (is.null(margin)) {
    return(NULL)
  }
  ggplot2::annotate("rect", xmin = -margin, xmax = margin, ymin = -Inf, ymax = Inf,
                    fill = pal$faint, alpha = 0.18)
}

# Subtitle: the intervals and, with a band, the margin.
gg_subtitle <- function(opts, band) {
  paste(c(plot_interval_note(opts$level), if (!is.null(band)) margin_note(band)),
        collapse = " \u00b7 ")
}

# Interactions ------------------------------------------------------------------

#' Plot estimated interactions with ggplot2
#'
#' The plots of [plot.must_interactions()] as ggplot objects, which can be
#' modified, combined and saved with the tools of ggplot2: call
#' `ggplot2::autoplot()`, or `autoplot()` with ggplot2 attached. Several
#' responses (`response`) are drawn as panels of one figure, as are the
#' sets of `type = "effects"`, `"models"` and `"time"`: one figure for a
#' whole experiment. The legends go at the bottom.
#'
#' @param object A `must_interactions` object from [estimate_interactions()].
#' @param type What to draw: `"effects"` (default), `"interactions"`,
#'   `"models"` or `"time"`, as in [plot.must_interactions()].
#' @param response Names of the responses to plot, one panel (or column of
#'   panels) each. Default: the first one.
#' @param classes How the class of each interaction is shown: `"auto"`
#'   (default) or `"codes"` (its code, `S+`, `S-`, `A+`, `A-` or `n.d.`, in
#'   the label, and with `type = "interactions"` its colour), or `"none"`.
#' @param ncol Number of columns of panels. Default: one for `type =
#'   "effects"` and `"interactions"`, chosen by ggplot2 for `"models"`.
#'   `type = "time"` draws a column per set and response.
#' @inheritParams plot.must_interactions
#' @param ... Not used.
#'
#' @return A ggplot object.
#'
#' @details
#' The points are filled when the adjusted p-value is below `alpha` and
#' open otherwise; diamonds have no p-value, and triangles come from a
#' treatment combination with only zeros (no interval). With an equivalence
#' margin, the interactions of `type = "interactions"` and `"models"` show
#' their verdict instead (filled when a deviation is detected, square when
#' it lies within the margin), and the plots on the relative scale draw the
#' margin as a shaded band, as in [plot.must_interactions()]. In `type =
#' "effects"` the effects of the stressors alone are blue, the expected
#' combined effect grey, the observed one black and the interaction orange,
#' with the palette of the package (see [must_palette()]); in
#' `type = "interactions"` each interaction takes the colour of its class,
#' from brick red (negative synergism) to blue (positive synergism); in
#' `type = "models"` each null model keeps its colour; and in `type =
#' "time"` each stressor keeps its colour in every set. Rows without an
#' estimate are marked `NE`. The class of each interaction is in the strip
#' of its panel (`type = "effects"`) or after its label. With several
#' responses, each panel has its own axis for the estimates, since the
#' responses have their own units (relative deviations, in `type =
#' "models"` and with `scale = "relative"`, share one). The theme is
#' [theme_must()].
#'
#' @seealso [plot.must_interactions()] for the same plots in base R.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("emmeans", quietly = TRUE)
#' jars <- expand.grid(
#'   salinity = c("ambient", "high"),
#'   warming = c("no", "yes"),
#'   replicate = 1:5,
#'   stringsAsFactors = FALSE
#' )
#' jars$jar <- seq_len(nrow(jars))
#' mu <- 40 * ifelse(jars$salinity == "high", 0.5, 1) *
#'   ifelse(jars$warming == "yes", 0.5, 1)
#' # Biomass with the same residual variation in each treatment cell
#' deviation <- c(-1, -0.5, 0, 0.5, 1)[jars$replicate]
#' jars$algae <- mu + deviation
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' model <- stats::lm(algae ~ salinity * warming, data = jars)
#' est <- estimate_interactions(model, design, null_models = c("AD", "MU"),
#'   n_sim = 1000, seed = 1)
#' # Build a plot that can be customized before drawing it
#' p <- ggplot2::autoplot(est, null_model = "MU")
#' \donttest{
#' p
#' # Both responses, under both null models
#' jars$snails <- (mu + deviation) / 4
#' fits <- fit_responses(jars, c("algae", "snails"), design,
#'   families = list(gaussian = stats::gaussian()), residual_checks = FALSE,
#'   seed = 1, quiet = TRUE)
#' est <- estimate_interactions(fits, null_models = c("AD", "MU"), n_sim = 1000, seed = 1)
#' ggplot2::autoplot(est, type = "models", response = c("algae", "snails"))
#' }
#' @exportS3Method ggplot2::autoplot
autoplot.must_interactions <- function(object, type = "effects", response = NULL,
                                       null_model = NULL, estimand = "net", time = NULL,
                                       set_id = NULL, context = NULL, scale = "model",
                                       classes = "auto", alpha = 0.05, labels = NULL,
                                       stressor_labels = NULL, label_style = "full",
                                       ncol = NULL, palette = NULL, ...) {
  call <- generic_call("autoplot")
  check_installed("ggplot2", "draw plots with autoplot()", version = "3.5.0", call = call)
  if (...length() > 0L) {
    abort_input(paste("Unknown argument(s). The arguments of autoplot() are listed in",
                      "?autoplot.must_interactions."), call = call)
  }
  check_choice(classes, c("auto", "codes", "none"), call = call)
  check_number(ncol, lower = 1, allow_null = TRUE, call = call)
  responses <- unique(object$estimates$response)
  if (length(responses) == 0L) abort_input("There are no estimates to plot.", call = call)
  if (is.null(response)) response <- responses[[1L]]
  if (!is.character(response) || length(response) == 0L || anyNA(response) ||
      !all(response %in% responses)) {
    abort_input(sprintf("`response` must be among the responses: %s.",
                        format_items(quote_items(responses))), call = call)
  }
  response <- unique(response)
  options <- lapply(response, function(r) {
    interaction_plot_options(
      object, type = type, response = r, null_model = null_model, estimand = estimand,
      time = time, set_id = set_id, context = context, scale = scale, group_by = "none",
      classes = if (classes == "none") "none" else "codes", alpha = alpha, labels = labels,
      stressor_labels = stressor_labels, label_style = label_style, label_width = 42,
      per_page = NULL, xlim = NULL, ylim = NULL, ylim_interaction = NULL, main = NULL,
      palette = palette, call = call
    )
  })
  pal <- plot_palette(options[[1L]]$palette)
  several <- length(response) > 1L
  switch(type,
         effects = gg_effects(object, options, pal, several, ncol),
         interactions = gg_interactions(object, options, pal, several, ncol),
         models = gg_models(object, options, pal, several, ncol),
         time = gg_time(object, options, pal, several, ncol))
}

# Rows of every response, with the response in the panel label when there
# are several.
gg_bind <- function(options, build, several) {
  parts <- lapply(options, function(opts) {
    rows <- build(opts)
    rows$panel_response <- rep(if (several) opts$response else "", nrow(rows))
    rows
  })
  rows <- do.call(rbind, parts)
  rows$panel_response <- factor(rows$panel_response, levels = unique(rows$panel_response))
  rows
}

# Panels with axes on every side of each (labelled only at the margins of
# the figure when the scales are fixed), so that every panel is boxed.
gg_facet_wrap <- function(column, scales = "fixed", ncol = NULL) {
  ggplot2::facet_wrap(stats::as.formula(paste("~", column)), scales = scales, ncol = ncol,
                      axes = "all", axis.labels = "margins")
}

# Joins labels element by element with a middle dot, skipping empty ones;
# the parts are recycled to the longest.
gg_join <- function(...) {
  parts <- list(...)
  n <- max(lengths(parts))
  parts <- lapply(parts, function(p) {
    p <- rep_len(as.character(p), n)
    p[is.na(p)] <- ""
    p
  })
  out <- parts[[1L]]
  for (p in parts[-1L]) {
    out <- ifelse(!nzchar(p), out, ifelse(!nzchar(out), p, paste0(out, " \u00b7 ", p)))
  }
  out
}

# One position on the y axis per row, in the order of the rows (the first
# at the top of its panel), labelled by `label`: the scale of the y axis and
# the rows with that position in `row`.
gg_row_axis <- function(rows) {
  key <- sprintf("r%05d", seq_len(nrow(rows)))
  rows$row <- factor(key, levels = rev(key))
  labels <- stats::setNames(as.character(rows$label), key)
  list(rows = rows, scale = ggplot2::scale_y_discrete(labels = function(b) unname(labels[b])))
}

# "NE" in the middle of the axis on the rows without an estimate (`columns`:
# the estimate and the bounds of its interval), or NULL. With `free`, each
# panel (`panel`) has its own axis, and its own middle.
gg_not_estimable <- function(rows, columns, panel, free, pal) {
  missing <- rows[is.na(rows[[columns[[1L]]]]), , drop = FALSE]
  if (nrow(missing) == 0L) {
    return(NULL)
  }
  middle <- function(r) {
    values <- unlist(r[columns], use.names = FALSE)
    values <- values[is.finite(values)]
    if (length(values) > 0L) mean(range(values)) else 0
  }
  missing$ne_at <- if (free) {
    at <- vapply(split(rows, rows[[panel]], drop = TRUE), middle, numeric(1))
    unname(at[as.character(missing[[panel]])])
  } else {
    rep(middle(rows), nrow(missing))
  }
  ggplot2::geom_text(data = missing, gg_aes(x = "ne_at", y = "row"), label = "NE",
                     colour = pal$soft, size = 3, inherit.aes = FALSE)
}

# Scale of the estimates of a null model, for the axis titles.
gg_scale_text <- function(object, null_model) {
  paste(unique(object$estimates$scale[object$estimates$null_model %in% null_model]),
        collapse = ", ")
}

gg_effects <- function(object, options, pal, several, ncol) {
  rows <- gg_bind(options, function(opts) {
    built <- effects_rows(object, opts)
    r <- built$rows
    class <- gsub("\n", " ", plot_class_names(r$class_code))
    show_class <- opts$classes != "none" & r$component == "interaction" & nzchar(class) &
      r$class_code != "n/a"
    r$block_class <- stats::ave(ifelse(show_class, class, ""), r$block,
                         FUN = function(v) paste(v[nzchar(v)], collapse = ""))
    r
  }, several)
  opts <- options[[1L]]
  rows$panel <- gg_join(rows$panel_response, rows$header, rows$block_class)
  rows$panel <- factor(rows$panel, levels = unique(rows$panel))
  axis <- gg_row_axis(rows)
  rows <- axis$rows
  rows$test <- gg_test(rows$p_adjusted, rows$status, opts$alpha)
  rows$test[rows$component == "expected"] <- "p not available"
  rows$part <- factor(c(single = "Stressor alone", expected = "Combined, expected",
                        combined = "Combined, observed",
                        interaction = "Interaction")[rows$component],
                      levels = c("Stressor alone", "Combined, expected", "Combined, observed",
                                 "Interaction"))
  colours <- c("Stressor alone" = pal$single, "Combined, expected" = pal$expected,
               "Combined, observed" = pal$combined, "Interaction" = pal$interaction)
  ggplot2::ggplot(rows, gg_aes(x = "estimate", y = "row", colour = "part")) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = pal$faint, linewidth = 0.4) +
    ggplot2::geom_linerange(gg_aes(xmin = "lower", xmax = "upper"), linewidth = 0.7,
                            na.rm = TRUE) +
    ggplot2::geom_point(gg_aes(shape = "test"), size = 2.3, stroke = 0.9, fill = "white",
                        na.rm = TRUE) +
    gg_not_estimable(rows, c("estimate", "lower", "upper"), "panel", several, pal) +
    axis$scale +
    ggplot2::scale_colour_manual(values = colours, name = NULL, drop = TRUE) +
    ggplot2::scale_shape_manual(values = gg_test_shapes(opts$alpha), name = NULL,
                                drop = TRUE) +
    # Responses have their own units: with several, each panel its own axis.
    gg_facet_wrap("panel", scales = if (several) "free" else "free_y",
                  ncol = if (is.null(ncol)) 1L else ncol) +
    ggplot2::labs(x = sprintf("Effects relative to the reference / interaction (%s, %s)",
                              opts$null_model, gg_scale_text(object, opts$null_model)),
                  y = NULL,
                  title = sprintf("%s \u00b7 %s \u00b7 %s interaction",
                                  paste(unique(rows$response), collapse = ", "),
                                  opts$null_model, opts$estimand),
                  subtitle = plot_interval_note(opts$level)) +
    gg_legend_order() +
    theme_must()
}

gg_interactions <- function(object, options, pal, several, ncol) {
  rows <- gg_bind(options, function(opts) interactions_rows(object, opts)$rows, several)
  opts <- options[[1L]]
  codes <- rows$class_code
  if (opts$classes != "none") {
    rows$label <- ifelse(nzchar(codes), paste0(rows$label, " [", codes, "]"), rows$label)
  }
  axis <- gg_row_axis(rows)
  rows <- axis$rows
  rows$test <- gg_point_kind(rows, opts$alpha)
  class_names <- c("S+" = "Positive synergism (S+)", "A-" = "Negative antagonism (A-)",
                   "n.d." = "No deviation detected", "A+" = "Positive antagonism (A+)",
                   "S-" = "Negative synergism (S-)", "n/a" = "Not applicable",
                   NC = "Not classified")
  if (opts$classes == "none") {
    rows$class <- factor(rep("Interaction", nrow(rows)))
    colours <- c(Interaction = pal$interaction)
  } else {
    rows$class <- factor(unname(class_names[codes]), levels = unname(class_names))
    points <- pal$class_points
    colours <- c(points[["+S"]], points[["-A"]], points[["AD"]], points[["+A"]],
                 points[["-S"]], points[["n/a"]], points[["NC"]])
    names(colours) <- unname(class_names)
  }
  relative <- opts$scale == "relative"
  band <- if (relative) opts$margin else NULL
  p <- ggplot2::ggplot(rows, gg_aes(x = "estimate", y = "row", colour = "class")) +
    gg_margin_band(band, pal) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = pal$faint, linewidth = 0.4) +
    ggplot2::geom_linerange(gg_aes(xmin = "lower", xmax = "upper"), linewidth = 0.7,
                            na.rm = TRUE) +
    ggplot2::geom_point(gg_aes(shape = "test"), size = 2.3, stroke = 0.9, na.rm = TRUE) +
    gg_not_estimable(rows, c("estimate", "lower", "upper"), "panel_response",
                     several && !relative, pal) +
    axis$scale +
    ggplot2::scale_colour_manual(values = colours, name = NULL, drop = TRUE) +
    ggplot2::scale_shape_manual(values = gg_kind_shapes(opts$alpha), name = NULL,
                                drop = TRUE) +
    ggplot2::labs(x = if (relative) {
      "Relative deviation: (observed - expected) / reference"
    } else {
      sprintf("%s interaction (%s)", opts$null_model, gg_scale_text(object, opts$null_model))
    }, y = NULL,
    title = sprintf("%s \u00b7 %s interaction", paste(unique(rows$response), collapse = ", "),
                    opts$estimand),
    subtitle = gg_subtitle(opts, band)) +
    gg_legend_order() +
    theme_must()
  if (several) {
    p <- p + gg_facet_wrap("panel_response", scales = if (relative) "free_y" else "free",
                           ncol = if (is.null(ncol)) 1L else ncol)
  }
  p
}

gg_models <- function(object, options, pal, several, ncol) {
  rows <- gg_bind(options, function(opts) {
    d <- plot_interaction_rows(object, opts)
    d$class_code <- plot_class_codes(object, d, opts$alpha)
    d$verdict <- plot_verdicts(object, d, opts$alpha)
    d$set_label <- plot_set_labels(d, opts)
    d$context_label <- ifelse(nzchar(d$context), plot_context_labels(d$context), "")
    d$time_label <- if (length(unique(d$time)) > 1L) plot_time_labels(d$time, opts) else ""
    d
  }, several)
  opts <- options[[1L]]
  rows$panel <- gg_join(rows$panel_response, rows$context_label, rows$set_label,
                        rows$time_label)
  rows$panel <- factor(rows$panel, levels = unique(rows$panel))
  models <- unique(rows$null_model)
  rows$model <- factor(rows$null_model, levels = models)
  rows$label <- if (opts$classes != "none") {
    ifelse(nzchar(rows$class_code), paste0(rows$null_model, " [", rows$class_code, "]"),
           rows$null_model)
  } else {
    rows$null_model
  }
  axis <- gg_row_axis(rows)
  rows <- axis$rows
  rows$test <- gg_point_kind(rows, opts$alpha)
  band <- opts$margin
  ggplot2::ggplot(rows, gg_aes(x = "relative", y = "row", colour = "model")) +
    gg_margin_band(band, pal) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = pal$faint, linewidth = 0.4) +
    ggplot2::geom_linerange(gg_aes(xmin = "relative_lower", xmax = "relative_upper"),
                            linewidth = 0.7, na.rm = TRUE) +
    ggplot2::geom_point(gg_aes(shape = "test"), size = 2.3, stroke = 0.9, na.rm = TRUE) +
    gg_not_estimable(rows, c("relative", "relative_lower", "relative_upper"), "panel", FALSE,
                     pal) +
    axis$scale +
    ggplot2::scale_x_continuous(labels = function(v) paste0(format(100 * v, trim = TRUE), "%")) +
    ggplot2::scale_colour_manual(values = pal$models[models], name = "Null model") +
    ggplot2::scale_shape_manual(values = gg_kind_shapes(opts$alpha), name = NULL,
                                drop = TRUE) +
    gg_facet_wrap("panel", scales = "free_y", ncol = ncol) +
    ggplot2::labs(x = "Deviation from the null model (% of the reference)", y = NULL,
                  title = sprintf("%s \u00b7 %s interaction",
                                  paste(unique(rows$response), collapse = ", "),
                                  opts$estimand),
                  subtitle = gg_subtitle(opts, band)) +
    gg_legend_order() +
    theme_must()
}

gg_time <- function(object, options, pal, several, ncol) {
  rows <- gg_bind(options, function(opts) time_rows(object, opts), several)
  opts <- options[[1L]]
  rows$panel <- gg_join(rows$panel_response, rows$set_panel)
  rows$panel <- factor(rows$panel, levels = unique(rows$panel))
  rows$part <- factor(rows$part, levels = c("Effects relative to the reference",
                                            "Net interaction"))
  # Each stressor keeps its colour, by its place among the stressors.
  stressor_series <- unique(rows$series[rows$component == "single"])
  position <- match(rows$stressor[match(stressor_series, rows$series)], opts$stressors)
  stressor_series <- stressor_series[order(position)]
  position <- sort(position)
  colours <- c(stats::setNames(pal$singles[(position - 1L) %% length(pal$singles) + 1L],
                               stressor_series),
               "Combined, expected" = pal$expected, "Combined, observed" = pal$combined,
               "Interaction" = pal$interaction)
  rows$series <- factor(rows$series, levels = names(colours))
  rows$test <- gg_test(rows$p_adjusted, rows$status, opts$alpha)
  times <- sort(unique(rows$time_value))
  width <- if (length(times) > 1L) 0.25 * min(diff(times)) else 0.5
  dodge <- ggplot2::position_dodge(width = width)
  # Lines join the series with two estimates or more in a panel; the rows
  # of the others stay, without estimate, so that every layer is dodged
  # alike.
  lines <- rows
  n_points <- stats::ave(as.numeric(!is.na(lines$estimate)), lines$panel, lines$part,
                         lines$series, FUN = sum)
  lines$estimate[n_points < 2] <- NA_real_
  missing <- rows[rows$part == "Net interaction" & is.na(rows$estimate), , drop = FALSE]
  # The name of the upper panels on two lines, so that it fits beside them
  # in short figures as well.
  part_labels <- ggplot2::labeller(part = ggplot2::label_wrap_gen(width = 18))
  facets <- if (several) {
    # Responses have their own units: each panel its own vertical axis.
    ggplot2::facet_wrap(~ panel + part, scales = "free_y", nrow = 2L, dir = "v",
                        axes = "all", axis.labels = "margins", labeller = part_labels)
  } else {
    ggplot2::facet_grid(part ~ panel, scales = "free_y", switch = "y", axes = "all",
                        axis.labels = "margins", labeller = part_labels)
  }
  p <- ggplot2::ggplot(rows, gg_aes(x = "time_value", y = "estimate", colour = "series",
                                    group = "series")) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = pal$faint, linewidth = 0.4) +
    ggplot2::geom_line(data = lines, position = dodge, linewidth = 0.5, na.rm = TRUE) +
    ggplot2::geom_linerange(gg_aes(ymin = "lower", ymax = "upper"), position = dodge,
                            linewidth = 0.6, na.rm = TRUE) +
    ggplot2::geom_point(gg_aes(shape = "test"), position = dodge, size = 2, stroke = 0.8,
                        fill = "white", na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = colours, name = NULL, drop = TRUE) +
    ggplot2::scale_shape_manual(values = gg_test_shapes(opts$alpha), name = NULL,
                                drop = TRUE) +
    ggplot2::scale_x_continuous(breaks = times) +
    facets +
    ggplot2::labs(x = plot_time_name(opts), y = NULL,
                  title = sprintf("%s \u00b7 %s \u00b7 net interaction over time",
                                  paste(unique(rows$response), collapse = ", "),
                                  opts$null_model),
                  subtitle = sprintf("%s; scale: %s%s", plot_interval_note(opts$level),
                                     gg_scale_text(object, opts$null_model),
                                     if (nrow(missing) > 0L) "; NE: not estimable" else "")) +
    gg_legend_order() +
    theme_must()
  if (nrow(missing) > 0L) {
    missing$estimate <- 0
    p <- p + ggplot2::geom_text(data = missing, label = "NE", size = 2.6, colour = pal$soft,
                                show.legend = FALSE)
  }
  if (opts$classes != "none" && any(nzchar(rows$class_code))) {
    codes <- rows[rows$part == "Net interaction" & nzchar(rows$class_code), , drop = FALSE]
    p <- p + ggplot2::geom_text(data = codes, gg_aes(label = "class_code"), vjust = -1.1,
                                size = 2.6, colour = pal$ink, show.legend = FALSE,
                                na.rm = TRUE)
  }
  p
}

# Long rows of type = "time": the effects of each stressor alone and the
# expected and observed combined effects (top panels) and the net
# interaction with its class (bottom panels), at the numeric times.
time_rows <- function(x, opts) {
  est <- x$estimates
  numeric_time <- suppressWarnings(as.numeric(est$time))
  keep <- est$response == opts$response & est$null_model == opts$null_model &
    (est$component %in% c("single", "expected", "combined") |
       (est$component == "interaction" & est$estimand %in% "net")) &
    is.finite(numeric_time) & plot_filter(est, opts)
  d <- est[keep, , drop = FALSE]
  if (!any(d$component == "interaction")) {
    abort_input(if (all(is.na(est$time))) {
      "type = \"time\" needs a design with sampling times (`time` in describe_design())."
    } else {
      "No sampling time (other than \"overall\") of the selection has net interactions to plot."
    }, call = opts$call)
  }
  d <- d[!duplicated(paste_key(d$context, d$set_id, d$time, d$component, d$stressor)), ,
         drop = FALSE]
  interactions <- d[d$component == "interaction", , drop = FALSE]
  interactions$class_code <- plot_class_codes(x, interactions, opts$alpha)
  d$class_code <- ""
  hit <- d$component == "interaction"
  d$class_code[hit] <- interactions$class_code[match(
    paste_key(d$context, d$set_id, d$time)[hit],
    paste_key(interactions$context, interactions$set_id, interactions$time)
  )]
  d$class_code[d$class_code %in% c("n/a", "NC")] <- ""
  first <- interactions[!duplicated(paste_key(interactions$context, interactions$set_id)), ,
                        drop = FALSE]
  labels <- plot_set_labels(first, opts)
  labels <- ifelse(nzchar(first$context),
                   paste0(plot_context_labels(first$context), " \u00b7 ", labels), labels)
  d$set_panel <- labels[match(paste_key(d$context, d$set_id),
                              paste_key(first$context, first$set_id))]
  d <- d[!is.na(d$set_panel), , drop = FALSE]
  d$series <- ifelse(d$component == "single",
                     paste(plot_stressor_names(d$stressor, opts), "alone"),
                     c(expected = "Combined, expected", combined = "Combined, observed",
                       interaction = "Interaction")[d$component])
  d$part <- ifelse(d$component == "interaction", "Net interaction",
                   "Effects relative to the reference")
  d$p_adjusted[d$component == "expected"] <- NA_real_
  d$time_value <- as.numeric(d$time)
  d
}

# Surfaces ----------------------------------------------------------------------

#' Draw interaction surfaces with ggplot2
#'
#' The maps of [plot.must_surfaces()] as ggplot objects: the interaction
#' (or the relative deviation) over the two gradients as a heat map with
#' isolines, outlining the regions where the simultaneous band excludes
#' zero, or the class of every point. Several responses, null models, `by`
#' groups or sampling times are drawn as panels of one figure; the legend
#' goes at the bottom.
#'
#' @param object A `must_surfaces` object from [estimate_surfaces()].
#' @param response,null_model,context,time What to draw, one panel per
#'   combination: names of responses and null models, `by` groups and
#'   sampling times (including `"overall"`). Default: the first of each
#'   (for times, `"overall"` if there are several). With `type =
#'   "interaction"`, the panels must share their scale: one response and
#'   null model (draw several with `type = "relative"`, net deviations only,
#'   or `type = "class"`).
#' @param ncol Number of columns of panels. Default: chosen by ggplot2.
#' @inheritParams plot.must_surfaces
#' @param ... Not used.
#'
#' @return A ggplot object.
#'
#' @details
#' The interaction follows the diverging ramp of the palette (with that of
#' the package, from brick red for negative values to blue for positive
#' ones through white at zero), symmetric around zero; the classes go from
#' blue (positive synergism) to brick red (negative synergism), with white
#' where no deviation was detected. Points of the grid outside the region
#' that the design covers are light grey, and the dots are the observed
#' combinations of levels. The theme is [theme_must()].
#'
#' @seealso [plot.must_surfaces()] for the same maps in base R.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' jars <- expand.grid(temperature = c(0, 2, 4, 6, 8), copper = c(0, 5, 10, 20, 40),
#'                     jar = 1:2)
#' mu <- 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
#'                   0.002 * jars$temperature * jars$copper)
#' jars$biomass <- stats::qgamma(c(0.3, 0.7)[jars$jar], shape = 25, scale = mu / 25)
#' design <- describe_design(jars, c("temperature", "copper"),
#'                           control = c(temperature = "0", copper = "0"))
#' fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
#'                     quiet = TRUE)
#' surf <- estimate_surfaces(fit, null_models = c("AD", "MU"), n_grid = 20, n_sim = 500,
#'                           seed = 1)
#' ggplot2::autoplot(surf, null_model = "MU")
#' # The classes under both null models, side by side
#' ggplot2::autoplot(surf, type = "class", null_model = c("AD", "MU"))
#' @exportS3Method ggplot2::autoplot
autoplot.must_surfaces <- function(object, type = "interaction", response = NULL,
                                   null_model = NULL, context = NULL, time = NULL,
                                   n_levels = 10L, points = TRUE, ncol = NULL, palette = NULL,
                                   ...) {
  call <- generic_call("autoplot")
  check_installed("ggplot2", "draw plots with autoplot()", version = "3.5.0", call = call)
  if (...length() > 0L) {
    abort_input(paste("Unknown argument(s). The arguments of autoplot() are listed in",
                      "?autoplot.must_surfaces."), call = call)
  }
  check_choice(type, c("interaction", "relative", "class"), call = call)
  check_number(n_levels, lower = 2, call = call)
  check_flag(points, call = call)
  check_number(ncol, lower = 1, allow_null = TRUE, call = call)
  pal <- plot_palette(resolve_palette(palette, call = call))
  grid <- object$grid
  if (is.null(grid) || nrow(grid) == 0L) {
    abort_input("There is no surface to draw.", call = call)
  }
  local <- identical(object$settings$type, "local")
  if (local && identical(type, "relative")) {
    abort_input(paste(
      "Local interactions have no relative deviation: draw `type = \"interaction\"` or",
      "`type = \"class\"`."
    ), call = call)
  }
  spec <- object$fit$design$spec
  s1 <- spec$stressors[[1L]]
  s2 <- spec$stressors[[2L]]
  pick <- function(value, column) {
    choices <- unique(as.character(grid[[column]]))
    if (is.null(value)) {
      if (identical(column, "time") && "overall" %in% choices) return("overall")
      return(choices[[1L]])
    }
    value <- as.character(value)
    if (length(value) == 0L || anyNA(value) || !all(value %in% choices)) {
      abort_input(sprintf("`%s` must be among %s.", column,
                          format_items(quote_items(choices))), call = call)
    }
    unique(value)
  }
  response <- pick(response, "response")
  null_model <- pick(null_model, "null_model")
  context <- pick(context, "context")
  with_time <- !all(is.na(grid$time))
  time <- if (with_time) pick(time, "time") else NA_character_
  if (identical(type, "class") && "DO" %in% null_model) {
    abort_input("The dominance model has no classes (see classify_interactions()).",
                call = call)
  }
  scales <- unique(paste_key(rep(response, each = length(null_model)),
                             rep(null_model, times = length(response))))
  if (identical(type, "interaction") && length(scales) > 1L) {
    abort_input(paste(
      "The interactions of different responses or null models are on different scales and",
      "cannot share a colour bar: draw one at a time, or several with `type = \"class\"`",
      if (local) "." else "or `type = \"relative\"`."
    ), call = call)
  }
  combos <- expand.grid(response = response, null_model = null_model, context = context,
                        time = time, stringsAsFactors = FALSE)
  panels <- lapply(seq_len(nrow(combos)), function(i) {
    cb <- combos[i, ]
    g <- grid[grid$response == cb$response & grid$null_model == cb$null_model &
                grid$context == cb$context &
                (if (with_time) grid$time %in% cb$time else TRUE), , drop = FALSE]
    if (!any(g$status == "ok")) {
      abort_input(sprintf("The interaction of '%s' under %s was not estimated on this surface.",
                          cb$response, cb$null_model), call = call)
    }
    sr <- object$surfaces$response == cb$response & object$surfaces$null_model == cb$null_model &
      object$surfaces$context == cb$context &
      (if (with_time) object$surfaces$time %in% cb$time else is.na(object$surfaces$time))
    crit <- object$surfaces$critical[sr]
    shown <- g$status %in% c("ok", "control")
    value <- if (identical(type, "relative")) g$relative else g$estimate
    value[!shown] <- NA
    if (identical(type, "relative")) value[g$status == "control"] <- 0
    excess <- if (length(crit) == 1L && is.finite(crit)) {
      abs(g$estimate) / g$se - crit
    } else {
      rep(NA_real_, nrow(g))
    }
    excess[g$status != "ok" | !is.finite(excess)] <- -1
    class <- g$class
    class[!shown] <- NA
    class[g$status == "control"] <- "AD"
    data.frame(x1 = g[[s1]], x2 = g[[s2]], value = value, excess = excess, class = class,
               combo = i, stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, panels)
  d$class <- factor(d$class, levels = surf_class_order)
  vary <- function(column) length(unique(combos[[column]])) > 1L
  time_label <- function(t) {
    ifelse(is.na(t), "", ifelse(t == "overall", "average over times", paste(spec$time, t)))
  }
  panel <- gg_join(if (vary("response")) combos$response else "",
                   if (vary("null_model")) null_model_name_vec(combos$null_model) else "",
                   if (vary("context")) combos$context else "",
                   if (vary("time")) time_label(combos$time) else "")
  panel <- factor(panel, levels = unique(panel))
  d$panel <- panel[d$combo]
  title <- gg_join(if (!vary("response")) response else "",
                   if (!vary("null_model")) {
                     paste0(null_model_name(null_model[[1L]]),
                            if (local) ", local interaction" else "")
                   } else {
                     if (local) "local interactions" else ""
                   },
                   if (!vary("context") && length(spec$by) > 0L) context else "",
                   if (!vary("time")) time_label(time) else "")
  alpha <- object$settings$alpha
  p <- ggplot2::ggplot(d, gg_aes(x = "x1", y = "x2"))
  if (identical(type, "class")) {
    order <- surf_class_order
    labels <- c("+S" = "+S more positive", "-A" = "-A less negative",
                "AD" = "AD none detected", "+A" = "+A less positive",
                "-S" = "-S more negative")
    p <- p +
      gg_cells(d, "class", all_keys = TRUE) +
      ggplot2::scale_fill_manual(values = pal$classes[order], labels = labels[order],
                                 na.value = pal$na, drop = FALSE, name = "Class",
                                 na.translate = FALSE) +
      ggplot2::guides(fill = ggplot2::guide_legend(
        nrow = 2L, byrow = TRUE, override.aes = list(colour = pal$soft, linewidth = 0.3),
        theme = ggplot2::theme(legend.title.position = "top")
      ))
    subtitle <- sprintf("Classes of Piggott et al. (2015)%s, simultaneous %s%% tests",
                        if (local) " from the local slopes" else "",
                        format(100 * (1 - alpha)))
  } else {
    top <- max(abs(d$value), na.rm = TRUE)
    if (!is.finite(top) || top == 0) top <- 1
    p <- p +
      gg_cells(d, "value") +
      ggplot2::scale_fill_gradientn(colours = pal$diverging(101L), limits = c(-top, top),
                                    na.value = pal$na,
                                    name = surf_scale_label(type, null_model[[1L]], local)) +
      ggplot2::guides(fill = gg_colourbar(pal))
    levels <- pretty(range(d$value, na.rm = TRUE), n_levels)
    levels <- levels[abs(levels) > 1e-12 * top]
    p <- p + gg_contours(d, "value", levels, colour = pal$soft, linewidth = 0.3)
    detected <- d[d$panel %in% unique(d$panel[d$excess > 0]), , drop = FALSE]
    if (nrow(detected) > 0L) {
      p <- p + gg_contours(gg_pad(detected, "excess"), "excess", 0, colour = pal$ink,
                           linewidth = 0.9)
    }
    subtitle <- if (nrow(detected) > 0L) {
      sprintf("Thick line: interaction detected (simultaneous %s%% band excludes 0)",
              format(100 * (1 - alpha)))
    } else {
      sprintf("No interaction detected (simultaneous %s%% band)", format(100 * (1 - alpha)))
    }
  }
  if (points) {
    observed <- lapply(seq_len(nrow(combos)), function(i) {
      o <- gg_observed(object, s1, s2, combos$context[[i]])
      o$panel <- rep(panel[[i]], nrow(o))
      o
    })
    p <- p + ggplot2::geom_point(data = unique(do.call(rbind, observed)),
                                 gg_aes(x = "x1", y = "x2"), inherit.aes = FALSE,
                                 size = 0.7, colour = pal$ink)
  }
  p <- p +
    ggplot2::coord_cartesian(expand = FALSE) +
    ggplot2::labs(x = s1, y = s2, title = if (nzchar(title)) title, subtitle = subtitle) +
    theme_must()
  if (nlevels(panel) > 1L) {
    p <- p + gg_facet_wrap("panel", ncol = ncol)
  }
  p
}

null_model_name_vec <- function(x) vapply(x, null_model_name, character(1), USE.NAMES = FALSE)

# A horizontal colour bar under the plot, with its title above it.
gg_colourbar <- function(pal) {
  ggplot2::guide_colourbar(theme = ggplot2::theme(
    legend.title.position = "top",
    legend.key.width = ggplot2::unit(14, "lines"),
    legend.key.height = ggplot2::unit(0.6, "lines"),
    legend.frame = ggplot2::element_rect(colour = pal$soft, linewidth = 0.3)
  ))
}

# The cells of the grids of the panels, filled by `fill`: a raster when the
# points of all panels lie on one regular grid, and otherwise rectangles that
# reach halfway to the neighbouring points, as image() draws them (a grid
# with the control lines inside the gradients is not regular).
gg_cells <- function(d, fill, all_keys = FALSE) {
  # With all_keys, the legend shows every level of a discrete fill, present
  # or not, as framed squares. The key glyph is given only then: ggplot2
  # 3.5.0 warns of a NULL key_glyph as an unknown parameter.
  if (gg_regular(d$x1) && gg_regular(d$x2)) {
    mapping <- gg_aes(x = "x1", y = "x2", fill = fill)
    if (all_keys) {
      return(ggplot2::geom_raster(data = d, mapping = mapping, show.legend = TRUE,
                                  key_glyph = "polygon"))
    }
    return(ggplot2::geom_raster(data = d, mapping = mapping))
  }
  parts <- lapply(split(d, d$panel, drop = TRUE), function(q) {
    b1 <- gg_bounds(q$x1)
    b2 <- gg_bounds(q$x2)
    i <- match(q$x1, b1$values)
    j <- match(q$x2, b2$values)
    q$xmin <- b1$lower[i]
    q$xmax <- b1$upper[i]
    q$ymin <- b2$lower[j]
    q$ymax <- b2$upper[j]
    q
  })
  cells <- do.call(rbind, parts)
  cells$panel <- factor(cells$panel, levels = levels(d$panel))
  mapping <- gg_aes(xmin = "xmin", xmax = "xmax", ymin = "ymin", ymax = "ymax", fill = fill)
  if (all_keys) {
    return(ggplot2::geom_rect(data = cells, mapping = mapping, inherit.aes = FALSE,
                              show.legend = TRUE, key_glyph = "polygon"))
  }
  ggplot2::geom_rect(data = cells, mapping = mapping, inherit.aes = FALSE)
}

gg_regular <- function(g) {
  step <- diff(sort(unique(g)))
  length(step) < 2L || all(abs(step - step[[1L]]) <= 1e-6 * step[[1L]])
}

gg_bounds <- function(g) {
  g <- sort(unique(g))
  if (length(g) == 1L) {
    return(list(values = g, lower = g - 0.5, upper = g + 0.5))
  }
  mid <- (g[-1L] + g[-length(g)]) / 2
  last <- length(g)
  list(values = g, lower = c(g[[1L]] - (g[[2L]] - g[[1L]]) / 2, mid),
       upper = c(mid, g[[last]] + (g[[last]] - g[[last - 1L]]) / 2))
}

# Contour lines of `column` at `breaks` in the panels where some break lies
# within its range (in the others there is none to draw, and stat_contour()
# warns), or NULL.
gg_contours <- function(d, column, breaks, colour, linewidth) {
  if (length(breaks) == 0L) {
    return(NULL)
  }
  keep <- vapply(split(d[[column]], d$panel, drop = TRUE), function(v) {
    v <- v[is.finite(v)]
    length(v) > 3L && any(breaks > min(v) & breaks < max(v))
  }, logical(1))
  d <- d[d$panel %in% names(keep)[keep], , drop = FALSE]
  if (nrow(d) == 0L) {
    return(NULL)
  }
  ggplot2::geom_contour(data = d, gg_aes(x = "x1", y = "x2", z = column), breaks = breaks,
                        colour = colour, linewidth = linewidth, na.rm = TRUE,
                        inherit.aes = FALSE)
}

# The rows of each panel's grid with a border of points one step beyond its
# edges, where `column` is below zero, so that its contour at zero closes
# within the cells of the edges.
gg_pad <- function(d, column) {
  parts <- lapply(split(d, d$panel, drop = TRUE), function(q) {
    g1 <- sort(unique(q$x1))
    g2 <- sort(unique(q$x2))
    step <- function(g) if (length(g) > 1L) min(diff(g)) else 1
    e1 <- c(g1[[1L]] - step(g1), g1, g1[[length(g1)]] + step(g1))
    e2 <- c(g2[[1L]] - step(g2), g2, g2[[length(g2)]] + step(g2))
    full <- expand.grid(x1 = e1, x2 = e2)
    full[[column]] <- -max(1, max(abs(q[[column]]), na.rm = TRUE))
    at <- match(paste_key(q$x1, q$x2), paste_key(full$x1, full$x2))
    full[[column]][at] <- q[[column]]
    full$panel <- rep(q$panel[[1L]], nrow(full))
    full
  })
  out <- do.call(rbind, parts)
  out$panel <- factor(out$panel, levels = levels(d$panel))
  out
}

# Observed combinations of levels of a `by` group.
gg_observed <- function(object, s1, s2, context) {
  data <- object$fit$data
  spec <- object$fit$design$spec
  keep <- if (length(spec$by) > 0L) {
    design_model_frame(data, object$fit$design)$.context %in% context
  } else {
    rep(TRUE, nrow(data))
  }
  unique(data.frame(x1 = as.numeric(as.character(data[[s1]][keep])),
                    x2 = as.numeric(as.character(data[[s2]][keep]))))
}

# Simulations -------------------------------------------------------------------

#' Plot simulated power with ggplot2
#'
#' The rates of [plot.must_simulation()] and the power maps of
#' [plot.must_surface_simulation()] as ggplot objects. Several sets,
#' sampling times, deviations or null models are drawn as panels of one
#' figure; the legend goes at the bottom.
#'
#' @param object A `must_simulation` object from [simulate_design()] or a
#'   `must_surface_simulation` object from [simulate_surfaces()].
#' @param set_id,context,time,null_model What to draw. For a
#'   `must_simulation`, the sets and sampling times (one panel each),
#'   the `by` group and the null models (one line each); default: the first
#'   set and group, the average over times (or the first time) and all null
#'   models. For a `must_surface_simulation`, the null models, `by` groups
#'   and times (one panel each); default: the first of each (for times,
#'   `"overall"`).
#' @param deviation For a `must_surface_simulation`, the simulated
#'   deviations to draw, one panel each. Default: the first one that is not
#'   zero.
#' @param type For a `must_surface_simulation`: `"power"` (default) or
#'   `"truth"`, as in [plot.must_surface_simulation()].
#' @param ncol Number of columns of panels. Default: chosen by ggplot2.
#' @inheritParams plot.must_simulation
#' @param ... Not used.
#'
#' @return A ggplot object.
#'
#' @details
#' Rates are drawn with an interval of two Monte Carlo standard errors;
#' filled points are power (the null model does not hold) and open ones the
#' type I error, with the significance level as a brick red dashed line.
#' Power maps follow the sequential ramp of the palette, from brick red (no
#' power) to blue, with the isolines of 20%, 40% and 60% and, thicker, 80%.
#' The theme is [theme_must()].
#'
#' @seealso [plot.must_simulation()], [plot.must_surface_simulation()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:5, stringsAsFactors = FALSE)
#' jars$jar <- seq_len(nrow(jars))
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' # (3 experiments per scenario only show the output; use 200 or more)
#' sim <- simulate_design(jars, design, control_mean = 10,
#'   effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = c(0, -0.2),
#'   null_models = c("MU", "AD"), families = list(gamma = stats::Gamma("log")),
#'   n_experiments = 3, seed = 1, quiet = TRUE)
#' ggplot2::autoplot(sim)
#' \donttest{
#' # Power over two gradients, under two null models
#' tanks <- expand.grid(temperature = c(0, 2, 4, 6, 8),
#'                      copper = c(0, 5, 10, 20, 40), tank = 1:2)
#' gradients <- describe_design(tanks, c("temperature", "copper"),
#'   control = c(temperature = "0", copper = "0"))
#' surf_sim <- simulate_surfaces(tanks, gradients, control_mean = 100,
#'   effects = list(temperature = function(x) exp(-0.06 * x),
#'                  copper = function(x) exp(-0.02 * x)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = 0.15,
#'   null_models = c("AD", "MU"), families = list(gamma = stats::Gamma("log")),
#'   n_experiments = 10, seed = 1, quiet = TRUE)
#' ggplot2::autoplot(surf_sim, null_model = c("AD", "MU"))
#' }
#' @exportS3Method ggplot2::autoplot
autoplot.must_simulation <- function(object, set_id = NULL, context = NULL, time = NULL,
                                     estimand = "net", null_model = NULL, ncol = NULL,
                                     palette = NULL, ...) {
  call <- generic_call("autoplot")
  check_installed("ggplot2", "draw plots with autoplot()", version = "3.5.0", call = call)
  if (...length() > 0L) {
    abort_input(paste("Unknown argument(s). The arguments of autoplot() are listed in",
                      "?autoplot.must_simulation."), call = call)
  }
  check_choice(estimand, c("net", "pure"), call = call)
  check_number(ncol, lower = 1, allow_null = TRUE, call = call)
  pal <- plot_palette(resolve_palette(palette, call = call))
  res <- object$results
  if (nrow(res) == 0L) {
    abort_input("There are no rates to plot: no interaction could be estimated.", call = call)
  }
  among <- function(value, choices, arg) {
    value <- as.character(value)
    if (length(value) == 0L || anyNA(value) || !all(value %in% choices)) {
      abort_input(sprintf("`%s` must be among %s.", arg, format_items(quote_items(choices))),
                  call = call)
    }
    unique(value)
  }
  context <- if (is.null(context)) res$context[[1L]] else among(context, unique(res$context),
                                                                 "context")
  res <- res[res$context %in% context, , drop = FALSE]
  set_id <- if (is.null(set_id)) res$set_id[[1L]] else among(set_id, unique(res$set_id),
                                                              "set_id")
  res <- res[res$set_id %in% set_id & res$estimand == estimand, , drop = FALSE]
  if (nrow(res) == 0L) {
    abort_input(sprintf("The sets have no %s interaction.", estimand), call = call)
  }
  if (!all(is.na(res$time))) {
    if (is.null(time)) time <- if ("overall" %in% res$time) "overall" else res$time[[1L]]
    time <- among(time, unique(res$time), "time")
    res <- res[res$time %in% time, , drop = FALSE]
  }
  models <- unique(res$null_model)
  if (!is.null(null_model)) models <- among(null_model, models, "null_model")
  res <- res[res$null_model %in% models, , drop = FALSE]
  res$model <- factor(res$null_model, levels = models)
  res$quantity <- factor(ifelse(res$quantity %in% "power", "power", "type I error"),
                         levels = c("type I error", "power"))
  res$low <- pmax(0, res$detected - 2 * res$detected_mc_se)
  res$high <- pmin(1, res$detected + 2 * res$detected_mc_se)
  spec <- object$design$spec
  res$panel <- gg_join(
    vapply(res$levels, compact_levels, character(1), control = spec$control,
           USE.NAMES = FALSE),
    if (length(context) > 1L) res$context else "",
    if (length(unique(res$time)) > 1L) {
      ifelse(res$time == "overall", "average over times", paste(spec$time, res$time))
    } else {
      ""
    }
  )
  res$panel <- factor(res$panel, levels = unique(res$panel))
  width <- if (length(unique(res$deviation)) > 1L) {
    0.04 * diff(range(res$deviation))
  } else {
    0.02
  }
  dodge <- ggplot2::position_dodge(width = width)
  p <- ggplot2::ggplot(res, gg_aes(x = "deviation", y = "detected", colour = "model",
                                   group = "model")) +
    ggplot2::geom_hline(yintercept = object$settings$alpha, linetype = 2,
                        colour = pal$reference, linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, colour = pal$faint, linewidth = 0.4) +
    ggplot2::geom_line(position = dodge, linewidth = 0.6) +
    ggplot2::geom_linerange(gg_aes(ymin = "low", ymax = "high"), position = dodge,
                            linewidth = 0.6, na.rm = TRUE) +
    ggplot2::geom_point(gg_aes(shape = "quantity"), position = dodge, size = 2.2,
                        stroke = 0.9) +
    ggplot2::scale_colour_manual(values = pal$models[models], name = "Null model") +
    ggplot2::scale_shape_manual(values = c("type I error" = 1, "power" = 16), name = NULL,
                                drop = TRUE) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Simulated deviation (share of the control mean)",
                  y = "Share of experiments with a detected interaction",
                  subtitle = sprintf("%d experiments per scenario; dashed line: alpha = %s",
                                     object$settings$n_experiments,
                                     format(object$settings$alpha))) +
    gg_legend_order() +
    theme_must()
  pure <- if (identical(estimand, "pure")) "pure interaction" else ""
  if (nlevels(res$panel) > 1L) {
    p <- p + gg_facet_wrap("panel", ncol = ncol)
    if (nzchar(pure)) p <- p + ggplot2::labs(title = "Pure interaction")
  } else {
    p <- p + ggplot2::labs(title = gg_join(levels(res$panel), pure))
  }
  p
}

#' @rdname autoplot.must_simulation
#' @exportS3Method ggplot2::autoplot
autoplot.must_surface_simulation <- function(object, type = "power", deviation = NULL,
                                             null_model = NULL, context = NULL, time = NULL,
                                             ncol = NULL, palette = NULL, ...) {
  call <- generic_call("autoplot")
  check_installed("ggplot2", "draw plots with autoplot()", version = "3.5.0", call = call)
  if (...length() > 0L) {
    abort_input(paste("Unknown argument(s). The arguments of autoplot() are listed in",
                      "?autoplot.must_surface_simulation."), call = call)
  }
  check_choice(type, c("power", "truth"), call = call)
  check_number(ncol, lower = 1, allow_null = TRUE, call = call)
  pal <- plot_palette(resolve_palette(palette, call = call))
  p <- object$power
  if (is.null(p) || nrow(p) == 0L) {
    abort_input("There is no surface to draw.", call = call)
  }
  spec <- object$design$spec
  s1 <- spec$stressors[[1L]]
  s2 <- spec$stressors[[2L]]
  if (is.null(deviation)) {
    others <- unique(p$deviation[p$deviation != 0])
    deviation <- if (length(others) > 0L) others[[1L]] else 0
  }
  if (!is.numeric(deviation) || length(deviation) == 0L || !all(deviation %in% p$deviation)) {
    abort_input(sprintf("`deviation` must be among the simulated deviations (%s).",
                        paste(format_number(unique(p$deviation)), collapse = ", ")),
                call = call)
  }
  deviation <- unique(deviation)
  pick <- function(value, column) {
    choices <- unique(as.character(p[[column]]))
    if (is.null(value)) {
      if (identical(column, "time") && "overall" %in% choices) return("overall")
      return(choices[[1L]])
    }
    value <- as.character(value)
    if (length(value) == 0L || anyNA(value) || !all(value %in% choices)) {
      abort_input(sprintf("`%s` must be among %s.", column,
                          format_items(quote_items(choices))), call = call)
    }
    unique(value)
  }
  null_model <- pick(null_model, "null_model")
  context <- pick(context, "context")
  with_time <- !all(is.na(p$time))
  time <- if (with_time) pick(time, "time") else NA_character_
  if (identical(type, "truth") && length(null_model) > 1L) {
    abort_input(paste(
      "The true interactions of different null models are on different scales and cannot",
      "share a colour bar: draw one null model at a time."
    ), call = call)
  }
  local <- identical(object$settings$estimate_args$type, "local")
  c1 <- as.numeric(spec$control[[s1]])
  c2 <- as.numeric(spec$control[[s2]])
  combos <- expand.grid(deviation = deviation, null_model = null_model, context = context,
                        time = time, stringsAsFactors = FALSE)
  panels <- lapply(seq_len(nrow(combos)), function(i) {
    cb <- combos[i, ]
    q <- p[p$deviation == cb$deviation & p$null_model == cb$null_model &
             p$context == cb$context & (if (with_time) p$time %in% cb$time else TRUE), ,
           drop = FALSE]
    if (nrow(q) == 0L) {
      return(NULL)
    }
    # As in the base plot: the full grid, with the control lines (where the
    # net deviation is zero and never detected) unless the interactions are
    # local.
    g1 <- sort(unique(c(q[[s1]], if (!local) c1)))
    g2 <- sort(unique(c(q[[s2]], if (!local) c2)))
    full <- expand.grid(x1 = g1, x2 = g2)
    full$value <- NA_real_
    full$value[match(paste_key(q[[s1]], q[[s2]]), paste_key(full$x1, full$x2))] <-
      if (identical(type, "power")) pmax(0, q$detected) else q$true_estimate
    if (!local) full$value[full$x1 == c1 | full$x2 == c2] <- 0
    full$combo <- rep(i, nrow(full))
    full
  })
  d <- do.call(rbind, panels)
  if (is.null(d)) {
    abort_input("There is no surface to draw for this selection.", call = call)
  }
  kept <- sort(unique(d$combo))
  combos <- combos[kept, , drop = FALSE]
  vary <- function(column) length(unique(combos[[column]])) > 1L
  time_label <- function(t) {
    ifelse(is.na(t), "", ifelse(t == "overall", "average over times", paste(spec$time, t)))
  }
  labels <- gg_join(
    if (vary("deviation")) paste("deviation", format_number_vec(combos$deviation)) else "",
    if (vary("null_model")) null_model_name_vec(combos$null_model) else "",
    if (vary("context")) combos$context else "",
    if (vary("time")) time_label(combos$time) else ""
  )
  panel <- factor(labels, levels = unique(labels))
  d$panel <- panel[match(d$combo, kept)]
  title <- gg_join(
    if (!vary("null_model")) null_model_name(combos$null_model[[1L]]) else "",
    if (!vary("deviation")) paste("deviation", format_number(combos$deviation[[1L]])) else "",
    if (!vary("context") && length(spec$by) > 0L) combos$context[[1L]] else "",
    if (!vary("time")) time_label(combos$time[[1L]]) else ""
  )
  g <- ggplot2::ggplot(d, gg_aes(x = "x1", y = "x2")) +
    gg_cells(d, "value")
  if (identical(type, "power")) {
    g <- g +
      ggplot2::scale_fill_gradientn(colours = pal$sequential(100L), limits = c(0, 1),
                                    na.value = pal$na, name = "Power") +
      gg_contours(d, "value", c(0.2, 0.4, 0.6), colour = pal$soft, linewidth = 0.3) +
      gg_contours(d, "value", 0.8, colour = pal$ink, linewidth = 0.9)
    subtitle <- sprintf(
      "Share of %d experiments detecting the interaction at each point (simultaneous %s%%)",
      object$settings$n_experiments, format(100 * (1 - object$settings$alpha))
    )
  } else {
    top <- max(abs(d$value), na.rm = TRUE)
    if (!is.finite(top) || top == 0) top <- 1
    levels <- pretty(range(d$value, na.rm = TRUE), 10)
    g <- g +
      ggplot2::scale_fill_gradientn(colours = pal$diverging(101L), limits = c(-top, top),
                                    na.value = pal$na,
                                    name = surf_scale_label("interaction", null_model[[1L]],
                                                            local)) +
      gg_contours(d, "value", levels[abs(levels) > 1e-12 * top], colour = pal$soft,
                  linewidth = 0.3)
    subtitle <- if (local) "True local interaction" else "True interaction"
  }
  observed <- lapply(seq_len(nrow(combos)), function(i) {
    cells <- object$design$cells
    if (length(spec$by) > 0L) cells <- cells[cells$context %in% combos$context[[i]], , drop = FALSE]
    data.frame(x1 = as.numeric(cells[[s1]]), x2 = as.numeric(cells[[s2]]),
               panel = rep(panel[[i]], nrow(cells)))
  })
  g <- g +
    ggplot2::geom_point(data = unique(do.call(rbind, observed)), gg_aes(x = "x1", y = "x2"),
                        inherit.aes = FALSE, size = 0.7, colour = pal$ink) +
    ggplot2::guides(fill = gg_colourbar(pal)) +
    ggplot2::coord_cartesian(expand = FALSE) +
    ggplot2::labs(x = s1, y = s2, title = if (nzchar(title)) title, subtitle = subtitle) +
    theme_must()
  if (nlevels(panel) > 1L) {
    g <- g + gg_facet_wrap("panel", ncol = ncol)
  }
  g
}

format_number_vec <- function(x) vapply(x, format_number, character(1), USE.NAMES = FALSE)
