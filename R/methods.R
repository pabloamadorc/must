#' Summarise estimated interactions
#'
#' `summary()` counts, for each response, sampling time, null model and
#' estimand, the interactions that were tested and those that deviate from
#' the null model, tabulates their classes (see [classify_interactions()])
#' and, with two or more null models, how often they agree (see
#' [compare_null_models()]). To plot the interactions, see
#' [plot.must_interactions()].
#'
#' @param object A `must_interactions` object from [estimate_interactions()].
#' @param alpha Significance level applied to the adjusted p-values.
#'   Default 0.05.
#' @param ... Not used.
#'
#' @return An object of class `summary.must_interactions`, a list with
#'   `interactions` (one row per response, time, null model and estimand:
#'   `n_sets`, `n_tested` (status `"ok"` or `"boundary"`), `n_deviating`
#'   (adjusted p-value below `alpha`), `n_positive`, `n_negative`,
#'   `n_boundary`, `n_not_estimable` and `n_other` (not identifiable, not
#'   defined or not applicable)), `classes` (number of sets of each class per
#'   response, time and null model), `agreement` (with two or more null
#'   models: number of interactions per response, time and estimand that are
#'   `n_robust`, `n_model_dependent`, `n_conflicting`, `n_none` or
#'   `n_not_compared`, and, with an equivalence `margin`,
#'   `n_robust_equivalent`, those within the margin under every null model;
#'   `NULL` otherwise), `verdicts` (with an equivalence
#'   `margin` in [estimate_interactions()]: number of interactions per
#'   response, time, null model and estimand with each verdict,
#'   `n_deviation`, `n_negligible`, `n_equivalent` and `n_inconclusive`;
#'   `NULL` otherwise), `deviations` (one row per tested net interaction,
#'   from [classify_interactions()]: its class, `class_support`, the relative
#'   deviation with its interval, `verdict` and `conclusion`) and
#'   `settings`. `print()` lists the largest detected deviations with their
#'   class, magnitude and conclusion: a class alone does not say how large a
#'   deviation is, nor whether it matters.
#'
#' @examples
#' jars <- expand.grid(
#'   salinity = c("ambient", "high"),
#'   warming = c("no", "yes"),
#'   replicate = 1:5,
#'   stringsAsFactors = FALSE
#' )
#' jars$jar <- seq_len(nrow(jars))
#' mu <- 40 * ifelse(jars$salinity == "high", 0.5, 1) *
#'   ifelse(jars$warming == "yes", 0.5, 1)
#' jars$algae <- stats::qpois(c(0.2, 0.35, 0.5, 0.65, 0.8)[jars$replicate], mu)
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' fits <- fit_responses(jars, "algae", design, residual_checks = FALSE,
#'   seed = 1, quiet = TRUE)
#' est <- estimate_interactions(fits, null_models = c("AD", "MU"), n_sim = 2000, seed = 1)
#' summary(est)
#' @name must_interactions-methods
NULL

#' @rdname must_interactions-methods
#' @export
summary.must_interactions <- function(object, alpha = 0.05, ...) {
  check_number(alpha, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  est <- object$estimates
  int <- est[est$component == "interaction", , drop = FALSE]
  keys <- c("response", "time", "null_model", "estimand")
  template <- data.frame(
    response = character(), time = character(), null_model = character(),
    estimand = character(), n_sets = integer(), n_tested = integer(),
    n_deviating = integer(), n_positive = integer(), n_negative = integer(),
    n_boundary = integer(), n_not_estimable = integer(), n_other = integer(),
    stringsAsFactors = FALSE
  )
  counts <- template
  if (nrow(int) > 0L) {
    group <- do.call(paste_key, unname(as.list(int[keys])))
    idx <- split(seq_len(nrow(int)), factor(group, levels = unique(group)))
    counts <- bind_rows_base(lapply(idx, function(i) {
      part <- int[i, , drop = FALSE]
      tested <- part$status %in% c("ok", "boundary")
      deviating <- tested & !is.na(part$p_adjusted) & part$p_adjusted < alpha
      data.frame(
        response = part$response[[1L]], time = part$time[[1L]],
        null_model = part$null_model[[1L]], estimand = part$estimand[[1L]],
        n_sets = nrow(part), n_tested = sum(tested), n_deviating = sum(deviating),
        n_positive = sum(deviating & part$estimate > 0),
        n_negative = sum(deviating & part$estimate < 0),
        n_boundary = sum(part$status == "boundary"),
        n_not_estimable = sum(part$status == "not_estimable"),
        n_other = sum(!tested & part$status != "not_estimable"),
        stringsAsFactors = FALSE
      )
    }), template)
  }
  classified <- classify_interactions(object, alpha = alpha)
  keep <- c("response", "context", object$design$spec$by, "time", "set_id", "stressors",
            "levels", "background", "null_model", "class", "class_support", "relative",
            "relative_lower", "relative_upper", "resolution", "min_margin", "verdict",
            "conclusion")
  deviations <- classified[!is.na(classified$conclusion), keep, drop = FALSE]
  rownames(deviations) <- NULL
  cls <- classified[classified$status == "ok", , drop = FALSE]
  class_levels <- c("AD", "+S", "-S", "+A", "-A")
  classes <- data.frame(response = character(), time = character(),
                        null_model = character(), stringsAsFactors = FALSE)
  for (cl in class_levels) {
    classes[[cl]] <- integer()
  }
  if (nrow(cls) > 0L) {
    group <- paste_key(cls$response, cls$time, cls$null_model)
    idx <- split(seq_len(nrow(cls)), factor(group, levels = unique(group)))
    classes <- bind_rows_base(lapply(idx, function(i) {
      row <- data.frame(response = cls$response[[i[[1L]]]], time = cls$time[[i[[1L]]]],
                        null_model = cls$null_model[[i[[1L]]]], stringsAsFactors = FALSE)
      for (cl in class_levels) {
        row[[cl]] <- sum(cls$class[i] == cl, na.rm = TRUE)
      }
      row
    }), classes)
  }
  agreement <- NULL
  if (length(object$settings$null_models) >= 2L) {
    agreement <- agreement_counts(compare_null_models(object, alpha = alpha))
  }
  verdicts <- NULL
  if (!is.null(object$settings$margin)) {
    verdicts <- verdict_counts(int, alpha)
  }
  structure(
    list(interactions = counts, classes = classes, agreement = agreement,
         verdicts = verdicts, deviations = deviations, settings = object$settings,
         alpha = alpha, control = object$design$spec$control),
    class = "summary.must_interactions"
  )
}

# Number of interactions with each verdict (see interaction_verdict()) per
# response, time, null model and estimand.
verdict_counts <- function(int, alpha) {
  template <- data.frame(
    response = character(), time = character(), null_model = character(),
    estimand = character(), n_deviation = integer(), n_negligible = integer(),
    n_equivalent = integer(), n_inconclusive = integer(), stringsAsFactors = FALSE
  )
  if (nrow(int) == 0L) {
    return(template)
  }
  v <- interaction_verdict(int$p_adjusted, int$p_equivalence_adjusted, int$status, alpha,
                           has_margin = TRUE)
  keys <- c("response", "time", "null_model", "estimand")
  group <- do.call(paste_key, unname(as.list(int[keys])))
  idx <- split(seq_len(nrow(int)), factor(group, levels = unique(group)))
  bind_rows_base(lapply(idx, function(i) {
    data.frame(
      response = int$response[[i[[1L]]]], time = int$time[[i[[1L]]]],
      null_model = int$null_model[[i[[1L]]]], estimand = int$estimand[[i[[1L]]]],
      n_deviation = sum(v[i] %in% "deviation"), n_negligible = sum(v[i] %in% "negligible"),
      n_equivalent = sum(v[i] %in% "equivalent"),
      n_inconclusive = sum(v[i] %in% "inconclusive"), stringsAsFactors = FALSE
    )
  }), template)
}

# Number of interactions of each kind of agreement per response, time and
# estimand.
agreement_counts <- function(cmp) {
  template <- data.frame(
    response = character(), time = character(), estimand = character(),
    n_robust = integer(), n_model_dependent = integer(), n_conflicting = integer(),
    n_none = integer(), n_not_compared = integer(), n_robust_equivalent = integer(),
    stringsAsFactors = FALSE
  )
  margin <- "equivalence" %in% names(cmp) && any(!is.na(cmp$equivalence))
  if (nrow(cmp) == 0L) {
    return(template)
  }
  group <- paste_key(cmp$response, cmp$time, cmp$estimand)
  idx <- split(seq_len(nrow(cmp)), factor(group, levels = unique(group)))
  bind_rows_base(lapply(idx, function(i) {
    a <- cmp$agreement[i]
    data.frame(
      response = cmp$response[[i[[1L]]]], time = cmp$time[[i[[1L]]]],
      estimand = cmp$estimand[[i[[1L]]]],
      n_robust = sum(a %in% "robust"), n_model_dependent = sum(a %in% "model_dependent"),
      n_conflicting = sum(a %in% "conflicting"), n_none = sum(a %in% "none"),
      n_not_compared = sum(is.na(a)),
      n_robust_equivalent = if (margin) sum(cmp$equivalence[i] %in% "robust") else NA_integer_,
      stringsAsFactors = FALSE
    )
  }), template)
}

#' @export
print.summary.must_interactions <- function(x, ...) {
  s <- x$settings
  inference <- switch(
    s$inference,
    simulation = "Krinsky-Robb simulation",
    resampling = "Krinsky-Robb simulation, AD and MU tested by resampling the units",
    "delta method"
  )
  cat(sprintf(
    "Interactions: %s; %s; adjusted p-values (%s) below %s\n",
    inference, correction_label(s), s$p_adjust, format(x$alpha)
  ))
  tab <- x$interactions
  if (nrow(tab) == 0L) {
    cat("No interaction was estimated.\n")
    return(invisible(x))
  }
  print_magnitudes(x)
  cat("\nDeviating / tested interactions by sampling time:\n")
  print(summary_wide(tab), row.names = FALSE)
  if (nrow(x$classes) > 0L) {
    cat("\nClasses of the net deviations (Piggott et al. 2015) by sampling time:\n")
    print(classes_wide(x$classes), row.names = FALSE)
  }
  if (!is.null(x$verdicts) && nrow(x$verdicts) > 0L) {
    cat(sprintf(paste0("\nVerdicts with an equivalence margin of +/-%s of the reference cell,",
                       " deviation/negligible/equivalent/inconclusive:\n"),
                format(x$settings$margin)))
    print(verdict_wide(x$verdicts), row.names = FALSE)
  }
  if (!is.null(x$agreement) && nrow(x$agreement) > 0L) {
    cat(sprintf("\nAgreement between null models (%s), robust/model-dependent/conflicting/none:\n",
                paste(x$settings$null_models, collapse = ", ")))
    print(agreement_wide(x$agreement), row.names = FALSE)
    if (any(!is.na(x$agreement$n_robust_equivalent))) {
      cat("\nWithin the equivalence margin under every null model:\n")
      print(agreement_wide(x$agreement, field = "n_robust_equivalent"), row.names = FALSE)
    }
  }
  cat("\nCounts of boundary tests and of rows not estimated: `$interactions`;",
      "classes: `$classes`.\n")
  invisible(x)
}

# The magnitude of every tested net interaction of a summary, in the order of
# the design: its relative deviation with its interval, the resolution (the
# half-width of that interval), the conclusion and the class with its
# support; then the range of the resolutions and, without an equivalence
# margin, what the inconclusive interactions leave open. Listing the largest
# detected deviations first would put first those that the selection by
# significance exaggerates most.
print_magnitudes <- function(x, n = 12L) {
  dev <- x$deviations
  if (is.null(dev) || nrow(dev) == 0L) {
    return(invisible(NULL))
  }
  resolution <- if (is.null(dev$resolution)) rep(NA_real_, nrow(dev)) else dev$resolution
  show <- data.frame(
    response = dev$response,
    time = dev$time,
    combination = set_combination(dev$levels, dev$stressors),
    background = compact_levels(dev$background, x$control),
    model = dev$null_model,
    relative = format_with_interval(dev$relative, dev$relative_lower, dev$relative_upper),
    resolution = ifelse(is.na(resolution), "", format_signif(resolution)),
    conclusion = dev$conclusion,
    class = ifelse(is.na(dev$class), "", dev$class),
    support = ifelse(is.na(dev$class_support), "", sprintf("%.2f", dev$class_support)),
    stringsAsFactors = FALSE
  )
  if (all(is.na(show$time))) {
    show$time <- NULL
  }
  if (!any(nzchar(show$background))) {
    show$background <- NULL
  }
  if (!any(nzchar(show$resolution))) {
    show$resolution <- NULL
  }
  if (!any(nzchar(show$support))) {
    show$support <- NULL
  }
  cat("\n")
  cat_wrapped(sprintf(
    paste0("Net interactions, in the order of the design (%d%s): (observed - expected) /",
           " reference [%s%% interval], resolution (half-width of the interval), conclusion",
           " and class (Piggott et al. 2015)%s:"),
    nrow(show), if (nrow(show) > n) sprintf(", first %d shown", n) else "",
    format(100 * x$settings$level),
    if (is.null(show$support)) "" else " with the share of the draws that give it (support)"
  ))
  print(utils::head(show, n), row.names = FALSE)
  finite <- resolution[is.finite(resolution)]
  if (length(finite) > 0L) {
    cat("\n")
    cat_wrapped(sprintf(
      paste("Resolution: the intervals spanned +/-%s of the reference cell (median %s);",
            "deviations smaller than this are detected in fewer than half of the",
            "experiments like this one, and those detected are likely to be overestimated",
            "(see design_analysis())."),
      if (length(finite) > 1L && min(finite) != max(finite)) {
        paste(format_signif(min(finite)), "to", format_signif(max(finite)))
      } else {
        format_signif(finite[[1L]])
      },
      format_signif(stats::median(finite))
    ))
  }
  if (is.null(x$settings$margin)) {
    undetected <- dev$conclusion %in% "inconclusive"
    narrowest <- if (is.null(dev$min_margin)) numeric() else dev$min_margin[undetected]
    narrowest <- narrowest[is.finite(narrowest)]
    cat("\n")
    cat_wrapped(sprintf(
      paste0("No equivalence margin: the relevance of the deviations was not assessed,",
             " and %d interaction(s) without a detected deviation are inconclusive",
             " (set `margin` in estimate_interactions())%s."),
      sum(undetected),
      if (length(narrowest) > 0L) {
        sprintf(paste("; these data could show equivalence only within margins of",
                      "+/-%s or wider (median of `min_margin`)"),
                format_signif(stats::median(narrowest)))
      } else {
        ""
      }
    ))
  }
  invisible(NULL)
}

# Numbers to two significant digits, as text.
format_signif <- function(x, digits = 2L) {
  vapply(x, function(z) if (is.na(z)) "NA" else format(signif(z, digits)), character(1))
}

# One row per response, null model and estimand; one column per time with
# "deviation/negligible/equivalent/inconclusive".
verdict_wide <- function(vd) {
  time <- ifelse(is.na(vd$time), "all", vd$time)
  times <- unique(time)
  key <- paste_key(vd$response, vd$null_model, vd$estimand)
  first <- !duplicated(key)
  out <- data.frame(response = vd$response[first], model = vd$null_model[first],
                    estimand = vd$estimand[first], stringsAsFactors = FALSE)
  for (t in times) {
    hit <- match(paste_key(key[first], t), paste_key(key, time))
    out[[t]] <- ifelse(is.na(hit), "", sprintf(
      "%d/%d/%d/%d", vd$n_deviation[hit], vd$n_negligible[hit], vd$n_equivalent[hit],
      vd$n_inconclusive[hit]
    ))
  }
  out
}

# One row per response and estimand; one column per time with
# "robust/model-dependent/conflicting/none", or the count in `field`.
agreement_wide <- function(ag, field = NULL) {
  time <- ifelse(is.na(ag$time), "all", ag$time)
  times <- unique(time)
  key <- paste_key(ag$response, ag$estimand)
  first <- !duplicated(key)
  out <- data.frame(response = ag$response[first], estimand = ag$estimand[first],
                    stringsAsFactors = FALSE)
  for (t in times) {
    hit <- match(paste_key(key[first], t), paste_key(key, time))
    out[[t]] <- if (is.null(field)) {
      ifelse(is.na(hit), "", sprintf(
        "%d/%d/%d/%d", ag$n_robust[hit], ag$n_model_dependent[hit], ag$n_conflicting[hit],
        ag$n_none[hit]
      ))
    } else {
      ifelse(is.na(hit), "", sprintf("%d", ag[[field]][hit]))
    }
  }
  out
}

# One row per response and null model; one column per time with the classes
# found ("3 AD, 1 -S").
classes_wide <- function(cl) {
  levels <- c("AD", "+S", "-S", "+A", "-A")
  time <- ifelse(is.na(cl$time), "all", cl$time)
  times <- unique(time)
  key <- paste_key(cl$response, cl$null_model)
  first <- !duplicated(key)
  out <- data.frame(response = cl$response[first], model = cl$null_model[first],
                    stringsAsFactors = FALSE)
  text <- vapply(seq_len(nrow(cl)), function(i) {
    n <- unlist(cl[i, levels])
    paste(paste(n[n > 0], levels[n > 0]), collapse = ", ")
  }, character(1))
  for (t in times) {
    hit <- match(paste_key(key[first], t), paste_key(key, time))
    out[[t]] <- ifelse(is.na(hit), "", text[hit])
  }
  out
}

# One row per response, null model and estimand; one column per time with
# "deviating/tested".
summary_wide <- function(tab) {
  time <- ifelse(is.na(tab$time), "all", tab$time)
  times <- unique(time)
  key <- paste_key(tab$response, tab$null_model, tab$estimand)
  first <- !duplicated(key)
  out <- data.frame(response = tab$response[first], model = tab$null_model[first],
                    estimand = tab$estimand[first], stringsAsFactors = FALSE)
  for (t in times) {
    hit <- match(paste_key(key[first], t), paste_key(key, time))
    out[[t]] <- ifelse(is.na(hit), "",
                       sprintf("%d/%d", tab$n_deviating[hit], tab$n_tested[hit]))
  }
  out
}

# Short label of the levels of the stressors of a set: "salinity=high +
# warming=yes".
set_combination <- function(levels, stressors) {
  vapply(seq_along(levels), function(i) {
    parts <- strsplit(levels[[i]], " | ", fixed = TRUE)[[1L]]
    in_set <- strsplit(stressors[[i]], " x ", fixed = TRUE)[[1L]]
    parts <- parts[sub("=.*$", "", parts) %in% in_set]
    paste(parts, collapse = " + ")
  }, character(1))
}

# "-0.32 [-0.48, -0.15]": values with their interval, to two significant
# digits; the value alone when the interval is missing.
format_with_interval <- function(estimate, lower, upper, digits = 2L) {
  one <- function(v) {
    vapply(v, function(z) if (is.na(z)) "NA" else format(signif(z, digits)), character(1))
  }
  out <- ifelse(is.na(lower) | is.na(upper), one(estimate),
                sprintf("%s [%s, %s]", one(estimate), one(lower), one(upper)))
  out[is.na(estimate)] <- ""
  out
}

# The tested net interactions of `x`, for print(): their class at `alpha`
# (classify_interactions()), the share of the draws with that class, their
# relative deviation with its interval and the conclusion.
print_net_deviations <- function(x, n, alpha = 0.05, label = "response") {
  cls <- classify_interactions(x, alpha = alpha)
  cls <- cls[!is.na(cls$conclusion), , drop = FALSE]
  if (nrow(cls) == 0L) {
    return(invisible(NULL))
  }
  show <- data.frame(
    response = cls$response,
    time = cls$time,
    combination = set_combination(cls$levels, cls$stressors),
    background = compact_levels(cls$background, x$design$spec$control),
    model = cls$null_model,
    class = ifelse(is.na(cls$class), "", cls$class),
    support = ifelse(is.na(cls$class_support), "", sprintf("%.2f", cls$class_support)),
    relative = format_with_interval(cls$relative, cls$relative_lower, cls$relative_upper),
    resolution = if (is.null(cls$resolution)) "" else {
      ifelse(is.na(cls$resolution), "", format_signif(cls$resolution))
    },
    conclusion = cls$conclusion,
    stringsAsFactors = FALSE
  )
  names(show)[[1L]] <- label
  if (all(is.na(show$time))) {
    show$time <- NULL
  }
  if (!any(nzchar(show$background))) {
    show$background <- NULL
  }
  if (!any(nzchar(show$support))) {
    show$support <- NULL
  }
  if (!any(nzchar(show$resolution))) {
    show$resolution <- NULL
  }
  cat("\n")
  cat_wrapped(sprintf(
    paste0("Net deviations (%d rows%s): class at alpha = %s (classify_interactions()),",
           "%s relative deviation (observed - expected) / reference [%s%% interval],",
           " resolution (half-width of the interval) and conclusion:"),
    nrow(show), if (nrow(show) > n) sprintf(", first %d shown", n) else "", format(alpha),
    if (is.null(show$support)) "" else " share of the draws with that class (support),",
    format(100 * x$settings$level)
  ))
  print(utils::head(show, n), row.names = FALSE)
  invisible(NULL)
}

# Text wrapped to the width of the console.
cat_wrapped <- function(text) {
  cat(strwrap(text, width = max(40L, getOption("width", 80L) - 2L)), sep = "\n")
}
