#' Plan the number of units of an experiment
#'
#' Repeats [simulate_design()] on the same design with different numbers of
#' units per treatment combination, and gives for each the resolution, power,
#' type I error, exaggeration and sign errors of the interactions and, with
#' an equivalence margin, the shares of each verdict: what an experiment of
#' each size can tell about an interaction, before it is run.
#'
#' @param data,design A template of the planned experiment and its
#'   description from [describe_design()], as in [simulate_design()]. The
#'   first unit of each treatment combination (in each `by` group), with all
#'   its sampling times, is copied to make the designs with `units` units per
#'   combination, which are described again with the settings of `design`.
#'   Designs with `groups` or `shared` rows are not supported: build a
#'   template for each size and give each to [simulate_design()].
#' @param units Numbers of units per treatment combination to compare: whole
#'   numbers, at least 2.
#' @param ... Arguments of [simulate_design()] (`control_mean`, `effects`,
#'   `family`, `deviation`, `null_models`, `margin`, `n_experiments`,
#'   `families`, `estimate_args`, `cores`, `seed`, ...), the same for every
#'   number of units. With a `seed`, every size uses it, so that the
#'   comparison between sizes is less noisy.
#' @param target Optional: a target resolution, a positive number on the
#'   scale of the relative deviation (0.25 means 25% of the reference cell).
#'   The output then gives, for each interaction, the fewest units whose
#'   median resolution is at most `target`. Default `NULL`.
#' @param quiet If `FALSE` (default), reports each size as it is simulated.
#'
#' @return An object of class `must_plan`, a list with `results` (the
#'   `results` of [simulate_design()] for every number of units, with the
#'   column `units` first), `target` (with a `target`: one row per contrast
#'   set, null model, sampling time and estimand, with the resolution of
#'   each size and `units_needed`, the fewest units that reach it, `NA` if
#'   none does; `NULL` otherwise), `simulations` (the [simulate_design()]
#'   object of each size, named by its number of units) and `settings`.
#'   `print()` shows the rates by size and `plot()` draws them.
#'
#' @details
#' The resolution of a design is the half-width of the interval of the
#' relative deviation (see "Resolution and magnitude" in
#' [estimate_interactions()]): a deviation of that size is detected in
#' about half of the experiments. It shrinks roughly with the square root of
#' the number of units, and it is the quantity to plan for: a design is
#' informative about an interaction when its resolution is smaller than the
#' deviations that matter, and an equivalence margin can only be met when it
#' is wider than about the resolution. Below that, detected interactions
#' exaggerate the true deviation (`exaggeration`), whichever inference is
#' used. Choose `units` and `margin` with the question in mind, before the
#' experiment, rather than the significance level after it.
#'
#' @seealso [simulate_design()], [design_analysis()],
#'   [estimate_interactions()].
#'
#' @examples
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:3, stringsAsFactors = FALSE)
#' jars$jar <- seq_len(nrow(jars))
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' plan <- plan_units(jars, design, units = c(3, 6),
#'   control_mean = 50, effects = list(salinity = c(high = 0.6), warming = c(yes = 0.7)),
#'   family = "gaussian", parameters = list(sd = 10), deviation = c(0, 0.3),
#'   families = list(gaussian = gaussian()), n_experiments = 5,
#'   estimate_args = list(n_sim = 300), target = 0.3, seed = 1, quiet = TRUE)
#' plan
#' plot(plan)
#' @export
plan_units <- function(data, design, units, ..., target = NULL, quiet = FALSE) {
  check_data_frame(data, allow_empty = FALSE)
  data <- as_plain_data_frame(data)
  check_design_object(design)
  check_flag(quiet)
  if (!is.numeric(units) || length(units) == 0L || anyNA(units) || any(!is.finite(units)) ||
      any(units != round(units)) || any(units < 2)) {
    abort_input("`units` must be whole numbers of units per treatment combination, at least 2.")
  }
  units <- sort(unique(as.integer(units)))
  check_number(target, lower = 0, include_lower = FALSE, allow_null = TRUE)
  args <- list(...)
  given <- names(args)
  if (length(args) > 0L && (is.null(given) || any(!nzchar(given)))) {
    abort_input("The arguments in `...` must be named arguments of simulate_design().")
  }
  spec <- design$spec
  if (!is.null(spec$groups) || !is.null(spec$shared)) {
    abort_input(paste(
      "plan_units() copies units within each treatment combination, which designs",
      "with `groups` or `shared` rows do not allow: build a template for each",
      "number of units and give each one to simulate_design()."
    ))
  }
  simulations <- list()
  results <- list()
  for (n in units) {
    if (!quiet) {
      message(sprintf("%d units per treatment combination", n))
    }
    template <- plan_template(data, design, n)
    sized <- plan_design(template, spec)
    sim <- do.call(simulate_design, c(list(data = template, design = sized, quiet = TRUE),
                                      args))
    simulations[[as.character(n)]] <- sim
    res <- sim$results
    results[[length(results) + 1L]] <- cbind(data.frame(units = rep(n, nrow(res))), res)
  }
  results <- bind_rows_base(results)
  first <- simulations[[1L]]$settings
  structure(
    list(
      results = results,
      target = if (is.null(target)) NULL else plan_target(results, target, spec$by),
      simulations = simulations,
      settings = list(units = units, target = target, margin = first$margin,
                      alpha = first$alpha, n_experiments = first$n_experiments,
                      null_models = first$null_models, deviation = first$deviation,
                      seed = first$seed)
    ),
    class = "must_plan"
  )
}

# The template with `n` units in each treatment combination: copies of the
# first unit of each combination (in each `by` group), with all its rows.
plan_template <- function(data, design, n) {
  spec <- design$spec
  roles <- c(spec$stressors, spec$by)
  key <- do.call(paste_key, unname(lapply(data[roles], as.character)))
  unit <- if (is.null(spec$unit)) seq_len(nrow(data)) else as.character(data[[spec$unit]])
  combos <- unique(key)
  pieces <- lapply(seq_along(combos), function(k) {
    rows <- which(key == combos[[k]])
    proto <- rows[unit[rows] == unit[rows[[1L]]]]
    copies <- lapply(seq_len(n), function(j) {
      d <- data[proto, , drop = FALSE]
      if (!is.null(spec$unit)) {
        d[[spec$unit]] <- sprintf("u%d.%d", k, j)
      }
      d
    })
    do.call(rbind, copies)
  })
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
}

# describe_design() on a template, with the settings of the original design.
plan_design <- function(template, spec) {
  baseline <- if (!is.null(spec$baseline_by)) spec$baseline_by else spec$baseline
  describe_design(template, stressors = spec$stressors, control = spec$control,
                  unit = spec$unit, time = spec$time, by = spec$by,
                  max_order = spec$max_order, baseline = baseline,
                  background = spec$background)
}

# For each contrast set, null model, time and estimand: the median resolution
# of each number of units (over the deviations simulated) and the fewest
# units whose resolution is at most `target`.
plan_target <- function(results, target, by) {
  keys <- c("context", by, "time", "set_id", "levels", "null_model", "estimand")
  group <- do.call(paste_key, unname(lapply(results[keys], as.character)))
  idx <- split(seq_len(nrow(results)), factor(group, levels = unique(group)))
  rows <- lapply(idx, function(i) {
    part <- results[i, , drop = FALSE]
    sizes <- sort(unique(part$units))
    res <- vapply(sizes, function(u) {
      v <- part$resolution[part$units == u]
      v <- v[is.finite(v)]
      if (length(v) == 0L) NA_real_ else stats::median(v)
    }, numeric(1))
    reached <- sizes[!is.na(res) & res <= target]
    row <- part[1L, keys, drop = FALSE]
    for (j in seq_along(sizes)) {
      row[[sprintf("resolution_%d", sizes[[j]])]] <- res[[j]]
    }
    row$target <- target
    row$units_needed <- if (length(reached) > 0L) min(reached) else NA_integer_
    row
  })
  out <- bind_rows_base(rows)
  rownames(out) <- NULL
  out
}

#' @export
print.must_plan <- function(x, n = 20L, ...) {
  s <- x$settings
  cat(sprintf(
    "<must_plan> %s units per treatment combination; %d experiments per size and deviation\n",
    paste(s$units, collapse = ", "), s$n_experiments
  ))
  cat(sprintf("Null models: %s; detected when the adjusted p < %s%s\n",
              paste(s$null_models, collapse = ", "), format_number(s$alpha),
              if (is.null(s$margin)) "" else sprintf("; margin %s", format_number(s$margin))))
  res <- x$results
  if (nrow(res) == 0L) {
    cat("No interaction could be estimated.\n")
    return(invisible(x))
  }
  show <- data.frame(units = res$units, deviation = format_number(res$deviation),
                     null_model = res$null_model, set = res$set_id, stringsAsFactors = FALSE)
  if (!all(is.na(res$time))) {
    show$time <- res$time
  }
  if (any(res$estimand == "pure")) {
    show$estimand <- res$estimand
  }
  show$rate <- ifelse(is.na(res$quantity), "detected", res$quantity)
  show$detected <- ifelse(is.na(res$detected), "-", sprintf("%.3f", res$detected))
  show$resolution <- ifelse(is.na(res$resolution), "-", format(signif(res$resolution, 2)))
  show$exaggeration <- ifelse(is.na(res$exaggeration), "-", sprintf("%.1f", res$exaggeration))
  show$wrong_sign <- ifelse(is.na(res$wrong_sign), "-", sprintf("%.3f", res$wrong_sign))
  if (!is.null(s$margin)) {
    show$equivalent <- ifelse(is.na(res$equivalent), "-", sprintf("%.3f", res$equivalent))
  }
  cat("\n")
  print(utils::head(show, n), row.names = FALSE)
  if (nrow(show) > n) {
    cat(sprintf("... %d more rows in $results\n", nrow(show) - n))
  }
  cat(paste("resolution: median half-width of the intervals of the relative deviation;",
            "exaggeration and wrong_sign: of the detected interactions.\n"))
  if (!is.null(x$target)) {
    tg <- x$target
    cat(sprintf("\nFewest units for a resolution of at most %s:\n", format_number(s$target)))
    print(data.frame(set = tg$set_id, null_model = tg$null_model,
                     units_needed = ifelse(is.na(tg$units_needed), "not reached",
                                           as.character(tg$units_needed)),
                     stringsAsFactors = FALSE), row.names = FALSE)
  }
  invisible(x)
}

#' Plot the planning of the number of units
#'
#' Draws, for one contrast set and null model, the rates of [plan_units()]
#' against the number of units per treatment combination: the share of the
#' experiments that detected an interaction (type I error without
#' interaction, power with one), the resolution of the design and the
#' exaggeration of the detected interactions.
#'
#' @param x A `must_plan` object from [plan_units()].
#' @param set_id,null_model,context,time,estimand The interaction to draw.
#'   Defaults: the first contrast set, null model and context, the average
#'   over times (`"overall"`) when there are sampling times, and `"net"`.
#' @param ... Not used.
#' @return Invisibly, the rows of `x$results` that were drawn.
#' @seealso [plan_units()].
#' @examples
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:3, stringsAsFactors = FALSE)
#' jars$jar <- seq_len(nrow(jars))
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' plan <- plan_units(jars, design, units = c(3, 6),
#'   control_mean = 50, effects = list(salinity = c(high = 0.6), warming = c(yes = 0.7)),
#'   family = "gaussian", parameters = list(sd = 10), deviation = c(0, 0.3),
#'   families = list(gaussian = gaussian()), n_experiments = 5,
#'   estimate_args = list(n_sim = 300), seed = 1, quiet = TRUE)
#' plot(plan)
#' @export
plot.must_plan <- function(x, set_id = NULL, null_model = NULL, context = NULL, time = NULL,
                           estimand = "net", ...) {
  res <- x$results
  if (nrow(res) == 0L) {
    abort_input("There are no rates to plot: no interaction could be estimated.")
  }
  check_choice(estimand, c("net", "pure"))
  pick <- function(value, column) {
    if (is.null(value)) {
      value <- if (identical(column, "time") && "overall" %in% res$time) "overall" else res[[column]][[1L]]
    }
    check_choice(as.character(value), unique(as.character(res[[column]])), arg = column)
    value
  }
  context <- pick(context, "context")
  set_id <- pick(set_id, "set_id")
  null_model <- pick(null_model, "null_model")
  keep <- res$context == context & res$set_id == set_id & res$null_model == null_model &
    res$estimand == estimand
  if (!all(is.na(res$time))) {
    time <- pick(time, "time")
    keep <- keep & res$time %in% time
  }
  d <- res[keep, , drop = FALSE]
  if (nrow(d) == 0L) {
    abort_input("No rates for that interaction: check `set_id`, `null_model` and `estimand`.")
  }
  pal <- plot_palette(NULL)
  withr::local_par(list(mfrow = c(1L, 3L), mar = c(4, 4.2, 2.6, 0.8), mgp = c(2.4, 0.7, 0),
                        fg = pal$ink, col.axis = pal$soft, col.lab = pal$ink, las = 1))
  sizes <- sort(unique(d$units))
  deviations <- sort(unique(d$deviation))
  colours <- grDevices::colorRampPalette(c(pal$single, pal$interaction))(length(deviations))
  by_dev <- function(column, dv) {
    vapply(sizes, function(u) {
      v <- d[[column]][d$units == u & d$deviation == dv]
      if (length(v) == 0L) NA_real_ else v[[1L]]
    }, numeric(1))
  }
  draw <- function(column, ylab, main, ylim, devs, reference = NULL) {
    graphics::plot(NA, xlim = range(sizes) + c(-0.2, 0.2), ylim = ylim, xaxt = "n",
                   xlab = "Units per treatment combination", ylab = ylab, bty = "l")
    graphics::axis(1, at = sizes)
    if (!is.null(reference)) graphics::abline(h = reference, lty = 2, col = pal$soft)
    for (k in seq_along(deviations)) {
      if (!deviations[[k]] %in% devs) next
      y <- by_dev(column, deviations[[k]])
      graphics::lines(sizes, y, col = colours[[k]], lwd = 1.6)
      graphics::points(sizes, y, pch = 21, bg = colours[[k]], col = colours[[k]])
    }
    graphics::title(main = main, cex.main = 1, font.main = 1, adj = 0)
  }
  draw("detected", "Share of experiments with a detection", "Detection", c(0, 1), deviations,
       reference = x$settings$alpha)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 1.6, col = colours, pch = 21,
                   pt.bg = colours, legend = paste("deviation", format_number(deviations)))
  res_lim <- range(c(0, d$resolution, x$settings$target), na.rm = TRUE)
  draw("resolution", "Median half-width of the interval", "Resolution", res_lim, deviations,
       reference = x$settings$target)
  positive <- deviations[deviations != 0]
  ex <- d$exaggeration[d$deviation %in% positive]
  ex_lim <- range(c(1, ex), na.rm = TRUE)
  if (!all(is.finite(ex_lim))) ex_lim <- c(1, 2)
  draw("exaggeration", "Exaggeration of detected interactions", "Exaggeration", ex_lim,
       positive, reference = 1)
  invisible(d)
}
