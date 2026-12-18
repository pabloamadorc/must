#' Design analysis of estimated interactions
#'
#' Tells, for each interaction, how likely an experiment like this one was to
#' detect a deviation of a plausible size, how much the deviations it detects
#' overestimate the true one and how often they have the wrong sign: the
#' power and the type M (magnitude) and type S (sign) errors of Gelman &
#' Carlin (2014), from the standard error of each relative deviation.
#'
#' @param x A `must_interactions` object from [estimate_interactions()].
#' @param plausible The true relative deviation, (observed - expected) /
#'   reference, considered plausible: a positive number on the scale of
#'   `relative` (0.2 means 20% of the reference cell). Default: the
#'   equivalence `margin` of `x`, the smallest deviation that matters; there
#'   is no default without one. Take it from outside these data (earlier
#'   studies, a pilot, the smallest deviation of interest), never from the
#'   estimates themselves: with the estimate as the true value the analysis
#'   only restates the p-value (Gelman & Carlin 2014).
#' @param alpha Significance level of the tests. Default 0.05.
#'
#' @return A data frame with one row per interaction tested: `response`,
#'   `context` and the `by` columns, `time`, `set_id`, `order`, `stressors`,
#'   `levels`, `background`, `null_model` and `estimand`, as in
#'   `x$estimates`; `relative`, `relative_se`, `df` and `resolution`, from
#'   the estimates; `detected` (adjusted p-value below `alpha`); `plausible`;
#'   `power` (the probability of detecting a deviation of size `plausible`);
#'   `exaggeration` (the expected ratio of the absolute detected deviation to
#'   `plausible`, the type M error); `wrong_sign` (the share of the detections
#'   with the sign opposite to the true deviation, the type S error); and
#'   `low_power` (`power` below 0.5: detections from such a design are
#'   likely to overstate the deviation). Rows without a standard error
#'   (combinations with only zeros, interactions not estimable) have `NA`.
#'
#' @details
#' A test is significant when the interval of the deviation excludes zero,
#' so the deviations that reach significance in an imprecise experiment are
#' those that happened to come out large: when the resolution of the
#' experiment (`resolution`, the half-width of the interval) is coarse
#' compared with the true deviation, the detected deviations exaggerate it,
#' and some have the wrong sign. The calculation treats the relative
#' deviation as an estimate that is unbiased for the true deviation `D`,
#' with a t distribution with the degrees of freedom of the interaction
#' (normal if they are infinite) and the scale `relative_se`: with
#' \eqn{c} the critical value at `alpha` and \eqn{\lambda = D / se}, the
#' power is \eqn{P(T > c - \lambda) + P(T < -c - \lambda)}, the share of
#' detections with the wrong sign is the second term divided by the power,
#' and the exaggeration is \eqn{E(|D + se\,T|) / D} over the significant
#' values of \eqn{T}, computed exactly from the moments of the t
#' distribution. The tests of [estimate_interactions()] are done on the
#' scale of each null model, so these are approximations for them; for the
#' design as a whole, [simulate_design()] gives the same quantities from
#' simulated experiments analysed with the whole workflow.
#'
#' A significant estimate from a design with low power tells the direction of
#' a deviation more reliably than its size. When `low_power` is `TRUE` for a
#' detected interaction, report its interval and resolution with it, and
#' read the point estimate as an overestimate.
#'
#' @references
#' Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
#' type S (sign) and type M (magnitude) errors. *Perspectives on
#' Psychological Science*, 9(6), 641–651. \doi{10.1177/1745691614551642}
#'
#' @seealso [estimate_interactions()] (`resolution`, `min_margin` and the
#'   section "Resolution and magnitude"), [simulate_design()],
#'   [plan_units()], [effect_sizes()].
#'
#' @examples
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:4, stringsAsFactors = FALSE)
#' jars$jar <- seq_len(nrow(jars))
#' jars$algae <- c(40.2, 21.1, 26.0, 18.9, 38.1, 19.4, 24.2, 16.0,
#'                 42.3, 22.8, 25.1, 17.7, 39.6, 20.3, 27.4, 15.2)
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' fits <- fit_responses(jars, "algae", design, families = list(gaussian = gaussian()),
#'   residual_checks = FALSE, seed = 1, quiet = TRUE)
#' est <- estimate_interactions(fits, null_models = c("AD", "MU"), margin = 0.2,
#'   n_sim = 2000, seed = 1)
#' # Power, exaggeration and sign errors for a deviation as large as the margin
#' design_analysis(est)[, c("null_model", "relative", "resolution", "power",
#'                          "exaggeration", "wrong_sign")]
#' @export
design_analysis <- function(x, plausible = NULL, alpha = 0.05) {
  check_interactions_object(x)
  if (is.null(plausible)) {
    plausible <- x$settings$margin
    if (is.null(plausible)) {
      abort_input(paste(
        "`plausible` has no default without an equivalence margin: give the true",
        "relative deviation you consider plausible (a share of the reference cell,",
        "such as 0.2), from earlier studies or the smallest deviation that matters,",
        "or declare a `margin` in estimate_interactions()."
      ))
    }
  }
  check_number(plausible, lower = 0, include_lower = FALSE)
  if (!is.finite(plausible)) {
    abort_input("`plausible` must be a finite number.")
  }
  check_number(alpha, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  est <- x$estimates
  int <- est[est$component == "interaction", , drop = FALSE]
  id_cols <- c("response", "context", x$design$spec$by, "time", "set_id", "order",
               "stressors", "levels", "background", "null_model", "estimand")
  out <- int[id_cols]
  out$relative <- int$relative
  out$relative_se <- column_or_na(int, "relative_se")
  out$df <- int$df
  out$resolution <- column_or_na(int, "resolution")
  tested <- int$status %in% c("ok", "boundary") & is.finite(int$p_adjusted)
  out$detected <- ifelse(tested, int$p_adjusted < alpha, NA)
  out$plausible <- rep(plausible, nrow(out))
  errors <- lapply(seq_len(nrow(out)), function(i) {
    design_errors(plausible, out$relative_se[[i]], out$df[[i]], alpha)
  })
  out$power <- vapply(errors, `[[`, numeric(1), "power")
  out$exaggeration <- vapply(errors, `[[`, numeric(1), "exaggeration")
  out$wrong_sign <- vapply(errors, `[[`, numeric(1), "wrong_sign")
  out$low_power <- ifelse(is.na(out$power), NA, out$power < 0.5)
  rownames(out) <- NULL
  out
}

# Power, expected exaggeration and share of significant estimates with the
# wrong sign of a two-sided test at `alpha` of an estimate distributed as
# D + se * T, with T a t variable with `df` degrees of freedom (normal if
# infinite). E(T 1{T > a}) = dt(a, df) (df + a^2) / (df - 1) for the t
# distribution (dnorm(a) for the normal), which gives the expected absolute
# estimate over the significant values without simulation. NA when the
# standard error or the degrees of freedom are missing, and the exaggeration
# when the t distribution has no mean (df <= 1).
design_errors <- function(D, se, df, alpha) {
  out <- list(power = NA_real_, exaggeration = NA_real_, wrong_sign = NA_real_)
  if (!is.finite(D) || D <= 0 || length(se) != 1L || !is.finite(se) || se <= 0 ||
      length(df) != 1L || is.na(df) || df <= 0) {
    return(out)
  }
  normal <- !is.finite(df)
  crit <- if (normal) stats::qnorm(1 - alpha / 2) else stats::qt(1 - alpha / 2, df)
  upper_tail <- function(q) if (normal) stats::pnorm(q, lower.tail = FALSE) else stats::pt(q, df, lower.tail = FALSE)
  lower_tail <- function(q) if (normal) stats::pnorm(q) else stats::pt(q, df)
  tail_mean <- function(q) {
    if (normal) {
      stats::dnorm(q)
    } else if (df > 1) {
      stats::dt(q, df) * (df + q^2) / (df - 1)
    } else {
      NA_real_
    }
  }
  lambda <- D / se
  a <- crit - lambda
  b <- -crit - lambda
  p_up <- upper_tail(a)
  p_low <- lower_tail(b)
  power <- p_up + p_low
  out$power <- power
  if (power <= 0) {
    return(out)
  }
  out$wrong_sign <- p_low / power
  # E((D + se T) 1{T > a}) + E(-(D + se T) 1{T < b}), with
  # E(T 1{T < b}) = -E(T 1{T > -b}) by symmetry.
  expected_abs <- D * p_up + se * tail_mean(a) - D * p_low + se * tail_mean(b)
  out$exaggeration <- expected_abs / (D * power)
  out
}

#' Interaction estimates for synthesis
#'
#' Returns every interaction tested, detected or not, with its magnitude on
#' the scale common to all null models, its standard error and the
#' information needed to combine it with other studies: the effect sizes of a
#' meta-analysis of interactions, free of the selection by significance that
#' counts of interaction classes carry.
#'
#' @param x A `must_interactions` object from [estimate_interactions()].
#' @param alpha Significance level of the tests, for `detected` and the
#'   intervals of the detected interactions. Default 0.05.
#'
#' @return A data frame with one row per interaction (net and pure):
#'   `response`, `context` and the `by` columns, `time`, `set_id`, `order`,
#'   `stressors`, `levels`, `background`, `null_model`, `scale` and
#'   `estimand`; the interaction on the scale of its null model (`estimate`,
#'   `se`, `lower`, `upper`, `df`, `p_value`, `p_adjusted`); its relative
#'   deviation (`relative`, `relative_se`, `relative_lower`,
#'   `relative_upper`, `resolution`, `min_margin`; see
#'   [estimate_interactions()]); `min_units` (the fewest units in a cell of
#'   its set); with an equivalence `margin`, `p_equivalence_adjusted` and
#'   `verdict` (see [classify_interactions()]); `detected`; `yi` and `vi`
#'   (the relative deviation and its sampling variance, `relative_se`^2, for
#'   meta-analysis software); and, for the detected interactions, `fcr_level`,
#'   `fcr_lower` and `fcr_upper` (an interval adjusted for the selection,
#'   see Details); `status`.
#'
#' @details
#' Syntheses that count synergies, antagonisms and additive interactions
#' across studies mix false detections, detections that exaggerate the true
#' deviation and deviations that the experiments could not detect, in
#' proportions that depend on the replication of each study (see "Resolution
#' and magnitude" in [estimate_interactions()]). A meta-analysis of the
#' magnitudes with their standard errors avoids this, provided that every
#' interaction is reported whatever its significance (Burgess et al. 2022).
#' `yi` and `vi` can be given to meta-analysis software, such as
#' `metafor::rma(yi, vi, data = effect_sizes(est))`. The relative deviation
#' is the same quantity under every null model, (observed - expected) /
#' reference, so studies analysed with different null models can be
#' compared on it; the deviations of one study that share cells (such as the
#' control) are correlated, which a synthesis should take into account.
#'
#' The intervals of the interactions that were detected are too narrow for
#' them as a group: interactions are detected because their estimates are
#' large. `fcr_lower` and `fcr_upper` widen them so that, on average, no
#' more than a share `alpha` of the intervals of the detected interactions
#' miss their true value (the false coverage-statement rate of Benjamini &
#' Yekutieli 2005): with R of m interactions detected in a family (those of a
#' response, null model and estimand, over which the p-values are adjusted),
#' each detected interaction gets an interval at the level 1 - R * alpha / m,
#' computed as `relative` plus or minus the quantile of the t distribution
#' with its degrees of freedom times `relative_se`.
#'
#' @references
#' Benjamini, Y., & Yekutieli, D. (2005). False discovery rate-adjusted
#' multiple confidence intervals for selected parameters. *Journal of the
#' American Statistical Association*, 100(469), 71–81.
#' \doi{10.1198/016214504000001907}
#'
#' Burgess, B. J., Jackson, M. C., & Murrell, D. J. (2022). Are experiment
#' sample sizes adequate to detect biologically important interactions
#' between multiple stressors? *Ecology and Evolution*, 12(9), e9289.
#' \doi{10.1002/ece3.9289}
#'
#' @seealso [estimate_interactions()], [design_analysis()],
#'   [report_interactions()].
#'
#' @examples
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:4, stringsAsFactors = FALSE)
#' jars$jar <- seq_len(nrow(jars))
#' jars$algae <- c(40.2, 21.1, 26.0, 18.9, 38.1, 19.4, 24.2, 16.0,
#'                 42.3, 22.8, 25.1, 17.7, 39.6, 20.3, 27.4, 15.2)
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#' fits <- fit_responses(jars, "algae", design, families = list(gaussian = gaussian()),
#'   residual_checks = FALSE, seed = 1, quiet = TRUE)
#' est <- estimate_interactions(fits, null_models = c("AD", "MU"), n_sim = 2000, seed = 1)
#' effect_sizes(est)[, c("null_model", "relative", "relative_se", "resolution",
#'                       "yi", "vi")]
#' @export
effect_sizes <- function(x, alpha = 0.05) {
  check_interactions_object(x)
  check_number(alpha, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  est <- x$estimates
  int <- est[est$component == "interaction", , drop = FALSE]
  by <- x$design$spec$by
  keep <- c("response", "context", by, "time", "set_id", "order", "stressors", "levels",
            "background", "null_model", "scale", "estimand", "estimate", "se", "lower",
            "upper", "df", "p_value", "p_adjusted", "relative")
  out <- int[keep]
  out$relative_se <- column_or_na(int, "relative_se")
  out$relative_lower <- int$relative_lower
  out$relative_upper <- int$relative_upper
  out$resolution <- column_or_na(int, "resolution")
  out$min_margin <- column_or_na(int, "min_margin")
  sets <- x$design$sets
  out$min_units <- sets$min_units[match(paste_key(int$context, int$set_id),
                                        paste_key(sets$context, sets$set_id))]
  has_margin <- !is.null(x$settings$margin)
  if (has_margin) {
    out$p_equivalence_adjusted <- int$p_equivalence_adjusted
    out$verdict <- interaction_verdict(int$p_adjusted, int$p_equivalence_adjusted,
                                       int$status, alpha, has_margin = TRUE)
  }
  tested <- int$status %in% c("ok", "boundary") & is.finite(int$p_adjusted)
  out$detected <- ifelse(tested, int$p_adjusted < alpha, NA)
  out$yi <- int$relative
  out$vi <- out$relative_se^2
  fcr <- fcr_intervals(out, tested, alpha)
  out$fcr_level <- fcr$level
  out$fcr_lower <- fcr$lower
  out$fcr_upper <- fcr$upper
  out$status <- int$status
  rownames(out) <- NULL
  out
}

# Intervals of the detected interactions adjusted for their selection
# (Benjamini & Yekutieli 2005), in the families of adjust_p_values(): at the
# level 1 - R * alpha / m, with R detected of m tested in the family.
fcr_intervals <- function(out, tested, alpha) {
  n <- nrow(out)
  level <- rep(NA_real_, n)
  lower <- rep(NA_real_, n)
  upper <- rep(NA_real_, n)
  if (n == 0L) {
    return(list(level = level, lower = lower, upper = upper))
  }
  family <- paste_key(out$response, out$null_model, out$estimand, out$time %in% "overall")
  for (f in unique(family[tested])) {
    in_family <- tested & family == f
    m <- sum(in_family)
    selected <- in_family & out$detected %in% TRUE
    r <- sum(selected)
    if (r == 0L) next
    lev <- 1 - r * alpha / m
    for (i in which(selected)) {
      se <- out$relative_se[[i]]
      df <- out$df[[i]]
      if (!is.finite(se) || is.na(df) || df <= 0 || !is.finite(out$relative[[i]])) next
      crit <- if (is.finite(df)) stats::qt(1 - (1 - lev) / 2, df) else stats::qnorm(1 - (1 - lev) / 2)
      level[[i]] <- lev
      lower[[i]] <- out$relative[[i]] - crit * se
      upper[[i]] <- out$relative[[i]] + crit * se
    }
  }
  list(level = level, lower = lower, upper = upper)
}

# Error unless `x` is the output of estimate_interactions().
check_interactions_object <- function(x, call = sys.call(-1)) {
  if (!inherits(x, "must_interactions")) {
    abort_input(sprintf(
      "`x` must be the output of estimate_interactions(), not %s.", describe_value(x)
    ), call = call)
  }
  invisible(x)
}

# A column of a data frame, or NA when objects made by earlier versions of
# must lack it.
column_or_na <- function(d, column) {
  if (column %in% names(d)) d[[column]] else rep(NA_real_, nrow(d))
}
