#' Simulate gradient experiments to estimate the power of response surfaces
#'
#' Simulates experiments with the levels, the replication and the sampling
#' times of a planned gradient design (two stressors at many levels), from
#' effects of the stressors that you set, and analyses each one as the real
#' data would be analysed: [fit_surfaces()], then [estimate_surfaces()]. For
#' each surface (`by` group and sampling time) and null model it returns how
#' often an interaction was detected somewhere on the surface (the type I
#' error when the null model holds, the power when it does not), which share
#' of the surface was detected, how often an interaction was detected where
#' there is none or with the wrong sign, and whether the simultaneous bands
#' contained the true surface; and, at every point of the grid, how often the
#' interaction there was detected: a map of power over the two gradients.
#'
#' @inheritParams simulate_design
#' @param data The planned layout: a data frame with one row per observation
#'   and the columns of the design, without responses; the data given to
#'   [describe_design()].
#' @param design The output of [describe_design()] for `data`, with two
#'   stressors whose levels are numbers, as [fit_surfaces()] needs. Designs
#'   with problems are not simulated.
#' @param effects Named list with, for each of the two stressors, its effect
#'   alone as a function of the dose (the level minus the control level):
#'   the mean response with that stressor alone relative to the control mean
#'   (1 = no effect), such as `function(x) 1 / (1 + (x / 10)^2)`. Functions
#'   give the true surface between the levels of the design. As in
#'   [simulate_design()], they may take arguments named after the `time` and
#'   `by` columns of the design.
#' @param deviation Numeric vector with the deviations from `truth` to
#'   simulate, each one a scenario: the mean of a combination is what `truth`
#'   expects from the stressors alone plus `deviation` times its weight (see
#'   `deviation_weights`) times the control mean. `0` simulates no
#'   interaction. No default: which deviation matters is a scientific
#'   decision.
#' @param deviation_weights `NULL` (default) or a function giving the weight
#'   of the deviation at each combination of doses. With `NULL`, the weight
#'   of a combination is |1 - w_a| |1 - w_b|, the product of the effects of
#'   the two stressors alone (w_a and w_b, relative to the control), divided
#'   by its largest value among the combinations of the design: the
#'   deviation then changes smoothly over the surface, vanishes where either
#'   stressor has no effect and is `deviation` (as a share of the control
#'   mean) where both act most strongly, as the difference between the
#'   multiplicative and the additive expectations does. A function receives
#'   a table of combinations (their stressor columns as text, the `time` and
#'   `by` columns, `n_stressed` and `expected`, the relative response that
#'   `truth` expects) and returns their weights, as in [simulate_design()]; it
#'   is called for the combinations of the design and for the points of the
#'   grid of [estimate_surfaces()], where it gives the true surface.
#' @param truth Null model by which the effects of the stressors alone
#'   combine in the simulated data: `"AD"`, `"MU"`, `"BL"`, `"DO"`, `"SAM"`
#'   or `"CA"`, as in [simulate_design()]. Default: the first of
#'   `null_models`.
#' @param null_models Null models with which every experiment is analysed,
#'   as in [estimate_surfaces()]: any of `"AD"`, `"MU"`, `"BL"`, `"DO"` and
#'   `"SAM"`. Default `"AD"`.
#' @param margin `NULL` (default) or the equivalence margin given to
#'   [estimate_surfaces()]: with it, the average share of the surface that
#'   reaches each verdict is reported too.
#' @param alpha Level of the simultaneous tests of [estimate_surfaces()].
#'   Default 0.05.
#' @param n_experiments Number of experiments simulated in each scenario.
#'   Default 200.
#' @param families `NULL` (default) or a named list of family objects,
#'   passed to [fit_surfaces()]: with `NULL`, the candidate distributions are
#'   those that [fit_surfaces()] chooses from the values of each response.
#' @param residual_checks Passed to [fit_surfaces()]. `FALSE` (default)
#'   skips the DHARMa checks, which take most of the time of a fit; `TRUE`
#'   needs DHARMa 0.5.1 or later.
#' @param fit_args,estimate_args Named lists of further arguments for
#'   [fit_surfaces()] (`interaction`, `k`, `adapt_k` or `n_sim_residuals`)
#'   and [estimate_surfaces()] (such as `n_grid`,
#'   `n_sim`, `too_far`, `overall` or `sam_shape`). Unless given here,
#'   `n_grid = 20` and `n_sim = 1000`, which make each experiment several
#'   times faster than the defaults of [estimate_surfaces()] with little
#'   change in the rates. The arguments that `simulate_surfaces()` sets (the
#'   data, responses, design, families, residual checks, null models, margin,
#'   alpha, sensitivity and seeds) cannot be given here.
#' @param cores Number of R processes that analyse the experiments: 1
#'   (default) analyses them in this session; more start that many
#'   background R sessions (which need must installed) and analyse batches
#'   of 20 experiments in parallel, with the same results.
#'
#' @return An object of class `must_surface_simulation`, a list with:
#'   * `results`: one row per scenario, null model, surface (`context` and
#'     the `by` columns, `time`): `deviation`, `truth`, `null_model`,
#'     `true_max` and `true_relative_max` (the largest absolute true
#'     interaction and relative deviation over the points of the grid),
#'     `quantity` (`"type I error"` when the true interaction is zero
#'     everywhere, `"power"` otherwise), `n_experiments`, `n_estimated`
#'     (experiments in which the surface was estimated), `detected` (share
#'     of them in which the interaction was detected somewhere on the
#'     surface: the global test of [estimate_surfaces()] below `alpha`),
#'     `detected_mc_se` (its Monte Carlo standard error), `share_detected`
#'     (average share of the surface with a detected interaction),
#'     `false_detected` (share of the experiments that detected an
#'     interaction at some point where the true interaction is zero or has
#'     the other sign), `coverage` (share of the experiments whose
#'     simultaneous band contained the true interaction at every point) and,
#'     with a `margin`, `share_equivalent` (average share of the surface
#'     found equivalent to the null model).
#'   * `power`: one row per scenario, null model, surface and point of the
#'     grid where the interaction is estimated, with the two stressor
#'     columns, `true_estimate`, `n_estimated`, `detected` (share of the
#'     experiments in which the interaction at that point was detected),
#'     `detected_positive`, `detected_negative` and `mean_estimate`.
#'   * `experiments`: one row per simulated experiment, null model and
#'     surface, with `p_global`, `detected`, `share_detected`, `covered`,
#'     `false_detected`, `status` and the `family` selected.
#'   * `truth`: the true mean of every treatment combination of the design
#'     in each scenario, as in [simulate_design()].
#'   * `design`, `settings` (the arguments, the seed and the versions of
#'     must, R and mgcv) and `diagnostics` (`failed`, `families` and
#'     `elapsed`, as in [simulate_design()]).
#'
#' @details
#' **How the data are generated.** As in [simulate_design()]: the mean of a
#' combination is the control mean times the relative response that `truth`
#' expects from the effects of the two stressors alone, plus `deviation`
#' times its weight times the control mean, and the responses are drawn
#' from `family` with the random intercepts of `random_sd`. The true
#' interaction at each point of the grid comes from the same rule applied
#' to the functions of `effects` at the doses of that point, with the
#' formulas of [estimate_surfaces()]; the average over times (`time =
#' "overall"`) is the average of the true interactions at each time.
#'
#' **What is counted.** An interaction is detected on a surface when the
#' global test of [estimate_surfaces()] (`p_global`, the largest
#' standardized interaction over the surface) is below `alpha`; this is
#' equivalent to a simultaneous band that excludes zero at some point. With
#' a true interaction of zero everywhere, its share is the familywise type I
#' error over the surface. `coverage` checks the simultaneous bands
#' against the true surface: it should be near `1 - alpha` when the model
#' describes the data well. The map in `power` tells where on the gradients
#' an interaction of the simulated size is found, which helps to choose the
#' levels of a design.
#'
#' @section Computing time:
#' Each experiment is a model fit and its estimates over the grid: about a
#' second for a single surface with the default settings here, more with
#' sampling times, `by` groups, random effects or several null models.
#' `cores` analyses batches of experiments in parallel; fixed `families`
#' avoid fitting several candidates.
#'
#' @seealso [plot.must_surface_simulation()] to draw the map of power.
#'
#' @examples
#' \donttest{
#' # Five temperatures and five copper concentrations, two jars each
#' jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
#'                     copper = c(0, 5, 10, 20, 40), jar = 1:2)
#' design <- describe_design(jars, c("temperature", "copper"),
#'   control = c(temperature = "0", copper = "0"))
#' # Biomass falls exponentially with each stressor; the multiplicative
#' # model holds (deviation 0) or the combination falls below it by up to
#' # 15% of the control (-0.15). (10 experiments only show the output; use
#' # 200 or more.)
#' sim <- simulate_surfaces(jars, design, control_mean = 100,
#'   effects = list(temperature = function(x) exp(-0.06 * x),
#'                  copper = function(x) exp(-0.02 * x)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = c(0, -0.15),
#'   null_models = "MU", families = list(gamma = stats::Gamma("log")),
#'   n_experiments = 10, seed = 1, quiet = TRUE)
#' sim
#' plot(sim, deviation = -0.15)
#' }
#' @export
simulate_surfaces <- function(data, design, control_mean, effects, family, parameters = list(),
                              sensitivity = FALSE, deviation, deviation_weights = NULL,
                              truth = NULL, null_models = "AD", margin = NULL, alpha = 0.05,
                              n_experiments = 200L, random_sd = NULL, time_correlation = NULL,
                              families = NULL, residual_checks = FALSE, fit_args = list(),
                              estimate_args = list(), cores = 1L, seed = NULL, quiet = FALSE) {
  check_data_frame(data, allow_empty = FALSE)
  data <- as_plain_data_frame(data)
  check_design_object(design)
  spec <- design$spec
  problems <- design$checks[design$checks$severity == "problem", , drop = FALSE]
  if (nrow(problems) > 0L) {
    abort_input(paste(
      "The design has problems that make the model invalid; fix them first:",
      paste0("\n* ", problems$message, collapse = "")
    ))
  }
  surf_check_design(design, call = sys.call())
  frame <- design_model_frame(data, design)
  family <- sim_check_family(family)
  parameters <- sim_check_parameters(parameters, family, data)
  check_flag(sensitivity)
  complement <- sensitivity && family %in% sim_binomial_families()
  if (missing(deviation)) {
    abort_input(paste(
      "`deviation` is required: the deviations from the null model to simulate, as a",
      "share of the control mean (0 for no interaction, e.g. c(0, -0.2))."
    ))
  }
  deviation <- sim_check_deviation(deviation)
  null_models <- surf_check_null_models(null_models, call = sys.call())
  truth <- if (is.null(truth)) null_models[[1L]] else truth
  check_choice(truth, c("AD", "MU", "BL", "DO", "SAM", "CA"))
  if (sensitivity && !complement && (!identical(truth, "AD") || !all(null_models == "AD"))) {
    abort_input(paste(
      "When an increase in a response that is not a proportion means sensitivity, only",
      "the additive null model applies: use `truth = \"AD\"` and `null_models = \"AD\"`,",
      "or simulate a response where higher means better."
    ))
  }
  check_number(margin, lower = 0, include_lower = FALSE, allow_null = TRUE)
  check_number(alpha, lower = 0, upper = 0.5, include_lower = FALSE, include_upper = FALSE)
  check_number(n_experiments, lower = 1)
  if (n_experiments != round(n_experiments)) {
    abort_input("`n_experiments` must be a whole number.")
  }
  n_experiments <- as.integer(n_experiments)
  random_sd <- sim_check_random_sd(random_sd, spec)
  time_correlation <- sim_check_time_correlation(time_correlation, spec, random_sd)
  families <- surf_check_families(families, "response", call = sys.call())
  check_flag(residual_checks)
  if (residual_checks) {
    check_installed(
      "DHARMa",
      "run the residual checks (or set `residual_checks = FALSE` to skip them)",
      version = dharma_version
    )
  }
  fit_args <- sim_check_args(fit_args, "fit_args",
                             c("data", "responses", "design", "families", "trials",
                               "residual_checks", "seed", "quiet"),
                             fun = "simulate_surfaces()")
  estimate_args <- sim_check_args(estimate_args, "estimate_args",
                                  c("fit", "null_models", "margin", "alpha", "sensitivity",
                                    "seed"),
                                  fun = "simulate_surfaces()")
  if (is.null(estimate_args$n_grid)) estimate_args$n_grid <- 20L
  if (is.null(estimate_args$n_sim)) estimate_args$n_sim <- 1000L
  cores <- sim_check_cores(cores)
  check_seed(seed)
  check_flag(quiet)
  if (!is.list(effects) || !all(vapply(effects, is.function, logical(1)))) {
    abort_input(paste(
      "`effects` must give the effect of each stressor alone as a function of its dose,",
      "e.g. `list(temperature = function(x) exp(-0.06 * x), copper = function(x)",
      "exp(-0.02 * x))`: the true surface between the levels comes from them."
    ))
  }
  if (!is.null(deviation_weights) && !is.function(deviation_weights)) {
    abort_input(paste(
      "`deviation_weights` must be NULL or a function of the combinations of doses: the",
      "true surface between the levels of the design needs weights at any dose."
    ))
  }
  opts <- simsurf_options(estimate_args)
  setup <- sim_setup(data, design, frame, control_mean, effects, deviation, deviation_weights,
                     truth, family, opts$sam_shape, complement)
  scale <- NULL
  if (is.null(deviation_weights)) {
    weights <- simsurf_default_weights(setup$cells, setup$effects, spec)
    setup$cells$weight <- weights$weight
    scale <- weights$scale
    setup$truth <- sim_truth_table(setup$cells, setup$control, deviation, spec, complement)
  }
  sim_check_means(setup$truth, family, random_sd, spec)
  sframe <- surf_frame(data, design)
  true_grid <- simsurf_truth(setup, design, sframe, data, opts, deviation, null_models, truth,
                             deviation_weights, scale)
  random <- sim_random_structure(frame, spec, random_sd, time_correlation)
  prefix <- sim_response_prefix(names(data))
  trials_col <- NULL
  if (family %in% sim_binomial_families()) {
    trials_col <- sim_trials_column(names(data), prefix)
    data[[trials_col]] <- parameters$trials_values
  }
  seed_given <- !is.null(seed)
  seed <- resolve_seed(seed)
  jobs <- withr::with_seed(seed, sim_draw_jobs(deviation, setup, frame, family, parameters,
                                               random_sd, random, n_experiments))
  shared <- list(
    analysis = "surface", data = data, design = design, prefix = prefix,
    trials_col = trials_col, null_models = null_models, margin = margin, alpha = alpha,
    families = families, residual_checks = residual_checks, fit_args = fit_args,
    estimate_args = estimate_args,
    sensitivity = sensitivity, digits = nchar(as.character(n_experiments)),
    truth = lapply(true_grid, function(t) t[, c("key", "true", "zero")])
  )
  analysed <- sim_analyse_jobs(jobs, shared, cores, deviation, n_experiments, quiet)
  experiments <- bind_rows_base(lapply(analysed, `[[`, "experiments"))
  summary <- simsurf_summarise(analysed, experiments, true_grid, design, deviation,
                               null_models, truth, n_experiments, margin)
  scenario <- vapply(analysed, `[[`, integer(1), "scenario")
  selected <- unlist(lapply(analysed, function(a) {
    stats::setNames(a$selected, rep(as.character(a$scenario), length(a$selected)))
  }))
  structure(
    list(
      results = summary$results,
      power = summary$power,
      experiments = experiments,
      truth = setup$truth,
      design = design,
      settings = list(
        control_mean = control_mean, effects = effects, family = family,
        parameters = parameters[setdiff(names(parameters), "trials_values")],
        sensitivity = sensitivity, deviation = deviation,
        deviation_weights = deviation_weights, truth = truth, null_models = null_models,
        margin = margin, alpha = alpha, n_experiments = n_experiments, random_sd = random_sd,
        time_correlation = time_correlation,
        families = if (is.null(families)) {
          NULL
        } else {
          vapply(families, function(f) f$family, character(1))
        },
        residual_checks = residual_checks, fit_args = fit_args,
        estimate_args = estimate_args, cores = cores, seed = seed, seed_given = seed_given,
        versions = analysis_versions(c("mgcv", if (residual_checks) "DHARMa"))
      ),
      diagnostics = list(
        failed = bind_rows_base(lapply(analysed, `[[`, "failed"),
                                template = data.frame(deviation = numeric(),
                                                      experiment = integer(),
                                                      reason = character(),
                                                      stringsAsFactors = FALSE)),
        families = sim_family_table(selected, deviation),
        elapsed = stats::setNames(vapply(seq_along(deviation), function(k) {
          sum(vapply(analysed[scenario == k], `[[`, numeric(1), "elapsed"))
        }, numeric(1)), format(deviation))
      )
    ),
    class = "must_surface_simulation"
  )
}

# Settings of estimate_surfaces() that the true surfaces need, with its
# defaults.
simsurf_options <- function(estimate_args) {
  get <- function(name, default) {
    if (is.null(estimate_args[[name]])) default else estimate_args[[name]]
  }
  opts <- list(n_grid = as.integer(get("n_grid", 40L)), too_far = estimate_args$too_far,
               overall = isTRUE(get("overall", TRUE)), sam_shape = get("sam_shape", 3.2))
  check_number(opts$n_grid, lower = 5, arg = "estimate_args$n_grid")
  check_number(opts$too_far, lower = 0, include_lower = FALSE, allow_null = TRUE,
               arg = "estimate_args$too_far")
  check_number(opts$sam_shape, lower = 0, include_lower = FALSE, arg = "estimate_args$sam_shape")
  opts
}

# Default weights of the deviation: |1 - w_a| |1 - w_b|, divided by its
# largest value among the combinations of two stressors acting together.
simsurf_default_weights <- function(cells, effects, spec, call = sys.call(-1)) {
  s <- spec$stressors
  multi <- cells$n_stressed >= 2L
  product <- numeric(nrow(cells))
  for (r in which(multi)) {
    i <- cells$place[[r]]
    product[[r]] <- abs(1 - effects$W[[s[[1L]]]][i, cells[[s[[1L]]]][[r]]]) *
      abs(1 - effects$W[[s[[2L]]]][i, cells[[s[[2L]]]][[r]]])
  }
  scale <- if (any(multi)) max(product[multi]) else 0
  if (!(scale > 0)) {
    abort_input(paste(
      "Neither stressor alone has any effect at the combinations of the design, so the",
      "default weights (the product of the single effects) are zero: give",
      "`deviation_weights` as a function of the doses."
    ), call = call)
  }
  list(weight = ifelse(multi, product / scale, 0), scale = scale)
}

# Key of a point of a surface, as in the grid of estimate_surfaces().
simsurf_key <- function(context, time, null_model, x1, x2) {
  paste_key(context, time, null_model, sprintf("%.17g", x1), sprintf("%.17g", x2))
}

# True interactions at the points of the grid of each surface, in each
# scenario: a list (one data frame per scenario) with `context`, the `by`
# columns, `time`, `null_model`, the two stressor columns, `key`, `true`,
# `true_relative` and `zero` (whether the true interaction is zero).
simsurf_truth <- function(setup, design, sframe, data, opts, deviation, null_models, truth,
                          weight_fun, scale) {
  spec <- design$spec
  s <- spec$stressors
  c1 <- as.numeric(spec$control[[1L]])
  c2 <- as.numeric(spec$control[[2L]])
  combos <- attr(sframe, "surfaces")
  places <- setup$places
  out <- lapply(deviation, function(d) list())
  for (ctx in unique(combos$context)) {
    here_combos <- combos[combos$context == ctx & !combos$before, , drop = FALSE]
    if (nrow(here_combos) == 0L) next
    here <- sframe[sframe$.context == ctx & sframe$.surf != "(none)", , drop = FALSE]
    grid <- surf_grid(here, spec, opts)
    pts <- grid$points
    est <- which(pts$inside & !pts$control)
    if (length(est) == 0L) next
    K <- nrow(here_combos)
    labels <- c(here_combos$time, if (opts$overall && K >= 2L) "overall")
    per_time <- lapply(seq_along(deviation), function(k) vector("list", K))
    for (k in seq_len(K)) {
      i <- match(paste_key(ctx, here_combos$time[[k]]), places$key)
      control <- setup$control[[i]]
      effect_at <- function(f, dose) {
        w <- rep(1, length(dose))
        away <- dose != 0
        if (any(away)) w[away] <- f(dose[away])
        w
      }
      fa <- setup$effects$funs[[s[[1L]]]][[i]]
      fb <- setup$effects$funs[[s[[2L]]]][[i]]
      wa <- effect_at(fa, grid$g1 - c1)[pts$i[est]]
      wb <- effect_at(fb, grid$g2 - c2)[pts$j[est]]
      x1 <- pts$x1[est]
      x2 <- pts$x2[est]
      expected <- switch(
        truth,
        AD = wa + wb - 1,
        MU = , BL = wa * wb,
        DO = pmin(wa, wb),
        SAM = sam_expected(cbind(wa, wb), opts$sam_shape),
        CA = vapply(seq_along(x1), function(p) {
          sim_ca_relative(list(fa, fb), c(x1[[p]] - c1, x2[[p]] - c2))
        }, numeric(1))
      )
      weight <- if (is.null(weight_fun)) {
        abs(1 - wa) * abs(1 - wb) / scale
      } else {
        table <- data.frame(stats::setNames(list(as.character(x1), as.character(x2)), s),
                            stringsAsFactors = FALSE)
        if (!is.null(spec$time)) table[[spec$time]] <- sim_place_value(data, places, i, spec$time)
        for (b in spec$by) table[[b]] <- places[[b]][[i]]
        table$n_stressed <- 2L
        table$expected <- expected
        value <- tryCatch(weight_fun(table), error = function(e) e)
        if (inherits(value, "error") || !is.numeric(value) || length(value) != nrow(table) ||
            any(!is.finite(value))) {
          abort_input(paste(
            "The function given in `deviation_weights` must return one finite weight for",
            "each row of the table it receives, also at the doses between the levels of",
            "the design."
          ))
        }
        as.numeric(value)
      }
      for (j in seq_along(deviation)) {
        mean <- control * expected + deviation[[j]] * weight * control
        per_time[[j]][[k]] <- lapply(stats::setNames(null_models, null_models), function(nm) {
          q <- surf_quantities(nm, control, control * wa, control * wb, mean, opts$sam_shape)
          list(true = q$interaction, relative = q$relative)
        })
      }
    }
    for (j in seq_along(deviation)) {
      times <- per_time[[j]]
      if (length(labels) > K) {
        times[[K + 1L]] <- lapply(stats::setNames(null_models, null_models), function(nm) {
          list(true = Reduce(`+`, lapply(times[seq_len(K)], function(t) t[[nm]]$true)) / K,
               relative = Reduce(`+`, lapply(times[seq_len(K)], function(t) t[[nm]]$relative)) / K)
        })
      }
      for (k in seq_along(labels)) {
        for (nm in null_models) {
          tv <- times[[k]][[nm]]
          rows <- data.frame(context = rep(ctx, length(est)), stringsAsFactors = FALSE)
          rows <- cbind(rows, surf_by_columns(design, ctx, length(est)))
          rows$time <- labels[[k]]
          rows$null_model <- nm
          rows[[s[[1L]]]] <- pts$x1[est]
          rows[[s[[2L]]]] <- pts$x2[est]
          rows$key <- simsurf_key(ctx, labels[[k]], nm, pts$x1[est], pts$x2[est])
          rows$true <- tv$true
          rows$true_relative <- tv$relative
          out[[j]][[length(out[[j]]) + 1L]] <- rows
        }
      }
    }
  }
  lapply(out, function(rows) {
    t <- bind_rows_base(rows)
    if (!is.null(t)) {
      tol <- 1e-9 * max(1, max(abs(t$true), na.rm = TRUE))
      t$zero <- is.finite(t$true) & abs(t$true) <= tol
    }
    t
  })
}

# One batch: fit_surfaces() on its responses, then estimate_surfaces() on
# each experiment (one response at a time, which keeps the grids small), and
# their comparison with the true surfaces.
sim_analyse_surface_job <- function(job, shared) {
  started <- proc.time()[["elapsed"]]
  ids <- job$ids
  spec <- shared$design$spec
  responses <- paste0(shared$prefix, formatC(ids, width = shared$digits, flag = "0"))
  Y <- job$Y
  colnames(Y) <- responses
  sim_data <- cbind(shared$data, as.data.frame(Y, stringsAsFactors = FALSE))
  trials <- if (is.null(shared$trials_col)) {
    NULL
  } else {
    stats::setNames(rep(shared$trials_col, length(responses)), responses)
  }
  fit <- do.call(fit_surfaces, c(list(
    data = sim_data, responses = responses, design = shared$design,
    families = shared$families, trials = trials,
    residual_checks = isTRUE(shared$residual_checks), seed = job$fit_seed, quiet = TRUE
  ), shared$fit_args))
  ok <- vapply(fit$fits, function(f) identical(f$status, "ok"), logical(1))
  failed <- if (any(!ok)) {
    data.frame(deviation = job$deviation, experiment = ids[!ok],
               reason = vapply(fit$fits[!ok], function(f) f$reason, character(1)),
               stringsAsFactors = FALSE)
  } else {
    NULL
  }
  family_of <- vapply(fit$fits, function(f) {
    if (identical(f$status, "ok")) paste0(f$family, " (", f$link, ")") else NA_character_
  }, character(1))
  truth <- shared$truth[[job$scenario]]
  experiments <- list()
  counts <- NULL
  for (r in seq_along(responses)[ok]) {
    one <- fit
    one$fits <- fit$fits[r]
    est <- do.call(estimate_surfaces, c(list(
      fit = one, null_models = shared$null_models, margin = shared$margin,
      alpha = shared$alpha,
      sensitivity = if (isTRUE(shared$sensitivity)) responses[[r]] else NULL,
      seed = (job$estimate_seed + r) %% .Machine$integer.max
    ), shared$estimate_args))
    g <- est$grid
    key <- simsurf_key(g$context, g$time, g$null_model, g[[spec$stressors[[1L]]]],
                       g[[spec$stressors[[2L]]]])
    at <- match(key, truth$key)
    point <- g$status == "ok" & !is.na(at)
    tv <- truth$true[at]
    detected <- point & !is.na(g$p_simultaneous) & g$p_simultaneous < shared$alpha
    covered <- !point | (is.finite(tv) & g$lower <= tv & tv <= g$upper)
    wrong <- detected & (truth$zero[at] | sign(g$estimate) != sign(tv))
    surface <- factor(paste_key(g$context, g$time, g$null_model))
    s <- est$surfaces
    s_key <- paste_key(s$context, s$time, s$null_model)
    rows <- data.frame(deviation = rep(job$deviation, nrow(s)),
                       experiment = rep(ids[[r]], nrow(s)), stringsAsFactors = FALSE)
    for (col in c("null_model", "context", spec$by, "time", "status", "p_global", "detected")) {
      rows[[col]] <- s[[col]]
    }
    names(rows)[names(rows) == "detected"] <- "share_detected"
    rows$detected <- ifelse(s$status == "ok" & is.finite(s$p_global),
                            s$p_global < shared$alpha, NA)
    rows$covered <- ifelse(s$status == "ok",
                           unname(tapply(covered, surface, all)[s_key]), NA)
    rows$false_detected <- ifelse(s$status == "ok",
                                  unname(tapply(wrong, surface, any)[s_key]), NA)
    if (!is.null(shared$margin)) {
      rows$share_equivalent <- s$share_equivalent
    }
    rows$family <- family_of[[r]]
    experiments[[length(experiments) + 1L]] <- rows
    tab <- rowsum(cbind(n_estimated = as.numeric(point), detected = as.numeric(detected),
                        positive = as.numeric(detected & g$estimate > 0),
                        negative = as.numeric(detected & g$estimate < 0),
                        sum_estimate = ifelse(point, g$estimate, 0)),
                  key, reorder = FALSE)
    counts <- if (is.null(counts)) tab else simsurf_add_counts(counts, tab)
  }
  list(scenario = job$scenario, experiments = bind_rows_base(experiments), counts = counts,
       failed = failed, selected = unname(family_of[ok]),
       elapsed = proc.time()[["elapsed"]] - started)
}

# Sum of two tables of counts by point (rows named by key).
simsurf_add_counts <- function(a, b) {
  all <- rbind(a, b)
  rowsum(all, rownames(all), reorder = FALSE)
}

# Rates by scenario, null model and surface, and the map of power.
simsurf_summarise <- function(analysed, experiments, true_grid, design, deviation, null_models,
                              truth, n_experiments, margin) {
  spec <- design$spec
  by <- spec$by
  results <- list()
  power <- list()
  for (j in seq_along(deviation)) {
    tg <- true_grid[[j]]
    if (is.null(tg) || nrow(tg) == 0L) next
    here <- Filter(function(a) a$scenario == j && !is.null(a$counts), analysed)
    counts <- if (length(here) == 0L) NULL else {
      Reduce(simsurf_add_counts, lapply(here, `[[`, "counts"))
    }
    at <- if (is.null(counts)) rep(NA_integer_, nrow(tg)) else match(tg$key, rownames(counts))
    get <- function(col) {
      v <- if (is.null(counts)) rep(NA_real_, nrow(tg)) else counts[at, col]
      ifelse(is.na(at), 0, v)
    }
    n_est <- get("n_estimated")
    p <- tg[, c("context", by, "time", "null_model", spec$stressors), drop = FALSE]
    p <- cbind(data.frame(deviation = rep(deviation[[j]], nrow(tg))), p)
    p$true_estimate <- tg$true
    p$n_estimated <- as.integer(n_est)
    p$detected <- ifelse(n_est > 0, get("detected") / n_est, NA_real_)
    p$detected_positive <- ifelse(n_est > 0, get("positive") / n_est, NA_real_)
    p$detected_negative <- ifelse(n_est > 0, get("negative") / n_est, NA_real_)
    p$mean_estimate <- ifelse(n_est > 0, get("sum_estimate") / n_est, NA_real_)
    power[[length(power) + 1L]] <- p
    surfaces <- unique(tg[, c("context", by, "time", "null_model"), drop = FALSE])
    for (r in seq_len(nrow(surfaces))) {
      sf <- surfaces[r, , drop = FALSE]
      in_tg <- tg$context == sf$context & tg$null_model == sf$null_model &
        (tg$time %in% sf$time | (is.na(tg$time) & is.na(sf$time)))
      e <- experiments[experiments$deviation == deviation[[j]] &
                         experiments$context == sf$context &
                         experiments$null_model == sf$null_model &
                         (experiments$time %in% sf$time |
                            (is.na(experiments$time) & is.na(sf$time))), , drop = FALSE]
      tested <- e[!is.na(e$detected), , drop = FALSE]
      n_tested <- nrow(tested)
      rate <- if (n_tested > 0L) mean(tested$detected) else NA_real_
      true_max <- max(abs(tg$true[in_tg]), na.rm = TRUE)
      row <- cbind(data.frame(deviation = deviation[[j]], truth = truth,
                              stringsAsFactors = FALSE), sf)
      zero <- all(tg$zero[in_tg])
      row$true_max <- if (zero) 0 else true_max
      row$true_relative_max <- if (zero) 0 else max(abs(tg$true_relative[in_tg]), na.rm = TRUE)
      row$quantity <- if (zero) "type I error" else "power"
      row$n_experiments <- n_experiments
      row$n_estimated <- n_tested
      row$detected <- rate
      row$detected_mc_se <- if (n_tested > 0L) sqrt(rate * (1 - rate) / n_tested) else NA_real_
      row$share_detected <- if (n_tested > 0L) mean(tested$share_detected) else NA_real_
      row$false_detected <- if (n_tested > 0L) mean(tested$false_detected) else NA_real_
      row$coverage <- if (n_tested > 0L) mean(tested$covered) else NA_real_
      if (!is.null(margin)) {
        row$share_equivalent <- if (n_tested > 0L) mean(tested$share_equivalent) else NA_real_
      }
      results[[length(results) + 1L]] <- row
    }
  }
  results <- bind_rows_base(results)
  if (!is.null(results)) {
    results <- results[order(match(results$null_model, null_models),
                             match(results$deviation, deviation), method = "radix"), ,
                       drop = FALSE]
    rownames(results) <- NULL
  }
  list(results = results, power = bind_rows_base(power))
}

#' @export
print.must_surface_simulation <- function(x, n = 12L, ...) {
  s <- x$settings
  spec <- x$design$spec
  cat(sprintf("<must_surface_simulation> %d experiments per scenario (seed %s)\n",
              s$n_experiments, s$seed))
  cat(sprintf("Design: %s x %s, %d x %d levels%s%s\n", spec$stressors[[1L]],
              spec$stressors[[2L]], length(spec$levels[[1L]]), length(spec$levels[[2L]]),
              if (is.null(spec$time)) "" else {
                sprintf(", %d sampling times", length(unique(x$truth$time)))
              },
              if (length(spec$by) > 0L) {
                sprintf(" in %d groups", length(unique(x$design$cells$context)))
              } else {
                ""
              }))
  cat(sprintf("Simulated: %s; stressors alone combine as %s; deviation %s%s\n", s$family,
              s$truth, paste(format_number(s$deviation), collapse = ", "),
              if (is.null(s$deviation_weights)) {
                " (times the product of the single effects, 1 where they are largest)"
              } else {
                " (times the weights given)"
              }))
  cat(sprintf("Analysis: fit_surfaces() and estimate_surfaces(); null models %s; simultaneous tests at %s\n",
              paste(s$null_models, collapse = ", "), format_number(s$alpha)))
  failed <- nrow(x$diagnostics$failed)
  if (failed > 0L) {
    cat(sprintf("Models that failed: %d of %d experiments (see $diagnostics$failed)\n",
                failed, s$n_experiments * length(s$deviation)))
  }
  res <- x$results
  if (is.null(res) || nrow(res) == 0L) {
    cat("No surface could be estimated.\n")
    return(invisible(x))
  }
  show <- data.frame(deviation = format_number(res$deviation), null_model = res$null_model,
                     stringsAsFactors = FALSE)
  if (length(spec$by) > 0L) show$context <- res$context
  if (!all(is.na(res$time))) show$time <- res$time
  show$true_max <- format_number(signif(res$true_relative_max, 3))
  show$rate <- res$quantity
  fmt <- function(v) ifelse(is.na(v), "-", sprintf("%.3f", v))
  show$detected <- fmt(res$detected)
  show$mc_se <- fmt(res$detected_mc_se)
  show$share <- fmt(res$share_detected)
  show$false <- fmt(res$false_detected)
  show$coverage <- fmt(res$coverage)
  show$n <- res$n_estimated
  cat("\n")
  print(utils::head(show, n), row.names = FALSE)
  if (nrow(show) > n) {
    cat(sprintf("... %d more rows in $results\n", nrow(show) - n))
  }
  cat(paste(
    "true_max: largest true relative deviation on the surface; detected: share of",
    "experiments with an interaction detected somewhere; share: average share of the",
    "surface detected; false: detections where the truth is zero or of the other sign;",
    "coverage: simultaneous bands containing the whole true surface.\n"
  ))
  invisible(x)
}

#' Draw the power of a simulated gradient design over its surface
#'
#' Draws, for one scenario, null model and surface of a
#' [simulate_surfaces()] simulation, the share of the experiments in which
#' the interaction at each point of the grid was detected: a map of power
#' over the two gradients (or of type I error, where the true interaction is
#' zero), with isolines and the observed combinations of levels.
#'
#' @param x A `must_surface_simulation` object from [simulate_surfaces()].
#' @param deviation,null_model,context,time The scenario and surface to
#'   draw. Defaults: the first deviation other than zero (or zero), the first
#'   null model and group, and `"overall"` (or the first time).
#' @param type `"power"` (default) for the share of experiments with the
#'   interaction detected at each point, or `"truth"` for the true
#'   interaction.
#' @param main Title. Default: the null model, deviation and surface.
#' @param ... Not used.
#'
#' @return Invisibly, the rows of `x$power` that were drawn.
#'
#' @details The thick isoline marks 80% power.
#'
#' @examples
#' \donttest{
#' jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
#'                     copper = c(0, 5, 10, 20, 40), jar = 1:2)
#' design <- describe_design(jars, c("temperature", "copper"),
#'   control = c(temperature = "0", copper = "0"))
#' sim <- simulate_surfaces(jars, design, control_mean = 100,
#'   effects = list(temperature = function(x) exp(-0.06 * x),
#'                  copper = function(x) exp(-0.02 * x)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = -0.15,
#'   null_models = "MU", families = list(gamma = stats::Gamma("log")),
#'   n_experiments = 10, seed = 1, quiet = TRUE)
#' plot(sim)
#' plot(sim, type = "truth")
#' }
#' @export
plot.must_surface_simulation <- function(x, deviation = NULL, null_model = NULL, context = NULL,
                                         time = NULL, type = "power", main = NULL, ...) {
  check_choice(type, c("power", "truth"))
  p <- x$power
  if (is.null(p) || nrow(p) == 0L) {
    abort_input("There is no surface to draw.")
  }
  spec <- x$design$spec
  s1 <- spec$stressors[[1L]]
  s2 <- spec$stressors[[2L]]
  if (is.null(deviation)) {
    others <- unique(p$deviation[p$deviation != 0])
    deviation <- if (length(others) > 0L) others[[1L]] else 0
  }
  if (!is.numeric(deviation) || length(deviation) != 1L || !deviation %in% p$deviation) {
    abort_input(sprintf("`deviation` must be one of the simulated deviations (%s).",
                        paste(format_number(unique(p$deviation)), collapse = ", ")))
  }
  p <- p[p$deviation == deviation, , drop = FALSE]
  pick <- function(value, column, arg) {
    choices <- unique(p[[column]])
    if (is.null(value)) {
      if (identical(column, "time") && "overall" %in% choices) return("overall")
      return(choices[[1L]])
    }
    check_choice(as.character(value), as.character(choices), arg = arg)
    as.character(value)
  }
  null_model <- pick(null_model, "null_model", "null_model")
  p <- p[p$null_model == null_model, , drop = FALSE]
  context <- pick(context, "context", "context")
  p <- p[p$context == context, , drop = FALSE]
  if (!all(is.na(p$time))) {
    time <- pick(time, "time", "time")
    p <- p[p$time %in% time, , drop = FALSE]
  } else {
    time <- NULL
  }
  g1 <- sort(unique(c(p[[s1]], as.numeric(spec$control[[1L]]))))
  g2 <- sort(unique(c(p[[s2]], as.numeric(spec$control[[2L]]))))
  z <- matrix(NA_real_, length(g1), length(g2))
  value <- if (identical(type, "power")) p$detected else p$true_estimate
  z[cbind(match(p[[s1]], g1), match(p[[s2]], g2))] <- value
  # On the control lines the interaction is zero and never detected.
  z[g1 == as.numeric(spec$control[[1L]]), ] <- 0
  z[, g2 == as.numeric(spec$control[[2L]])] <- 0
  pal <- plot_palette()
  if (is.null(main)) {
    main <- paste0(null_model_name(null_model), ", deviation ", format_number(deviation),
                   if (length(spec$by) > 0L) paste0(", ", context) else "",
                   if (is.null(time)) {
                     ""
                   } else if (identical(time, "overall")) {
                     ", average over times"
                   } else {
                     paste0(", ", spec$time, " ", time)
                   })
  }
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::layout(matrix(1:2, nrow = 1L), widths = c(5, 1.6))
  graphics::par(mar = c(4.2, 4.2, 3.6, 1), col.axis = pal$ink, col.lab = pal$ink,
                col.main = pal$ink, fg = pal$soft)
  if (identical(type, "power")) {
    n_col <- 100L
    cols <- rev(grDevices::hcl.colors(n_col, "Blues 3"))
    breaks <- seq(0, 1, length.out = n_col + 1L)
    z[z < 0] <- 0
  } else {
    top <- max(abs(z), na.rm = TRUE)
    if (!is.finite(top) || top == 0) top <- 1
    n_col <- 101L
    cols <- rev(grDevices::hcl.colors(n_col, "Blue-Red 3"))
    breaks <- seq(-top, top, length.out = n_col + 1L)
  }
  graphics::image(g1, g2, z, col = cols, breaks = breaks, xlab = s1, ylab = s2, main = main,
                  useRaster = FALSE)
  if (sum(is.finite(z)) > 3L) {
    if (identical(type, "power")) {
      graphics::contour(g1, g2, z, levels = c(0.2, 0.4, 0.6), add = TRUE, col = pal$soft,
                        lwd = 0.8, labcex = 0.7, vfont = NULL)
      graphics::contour(g1, g2, z, levels = 0.8, add = TRUE, col = pal$ink, lwd = 2,
                        labcex = 0.75, vfont = NULL)
    } else {
      levels <- pretty(range(z, na.rm = TRUE), 10)
      levels <- levels[abs(levels) > 1e-12 * top]
      graphics::contour(g1, g2, z, levels = levels, add = TRUE, col = pal$soft, lwd = 0.7,
                        labcex = 0.65, vfont = NULL)
    }
  }
  cells <- x$design$cells
  if (length(spec$by) > 0L) cells <- cells[cells$context == context, , drop = FALSE]
  graphics::points(as.numeric(cells[[s1]]), as.numeric(cells[[s2]]), pch = 20, cex = 0.6,
                   col = pal$ink)
  graphics::box(col = pal$soft)
  graphics::mtext(if (identical(type, "power")) {
    sprintf("Share of %d experiments detecting the interaction at each point (simultaneous %s%%)",
            x$settings$n_experiments, format(100 * (1 - x$settings$alpha)))
  } else {
    "True interaction"
  }, side = 3, line = 0.3, adj = 0, cex = 0.75, col = pal$soft)
  graphics::par(mar = c(4.2, 0.8, 3.6, 3.6))
  mids <- (breaks[-1L] + breaks[-length(breaks)]) / 2
  graphics::image(1, mids, matrix(mids, nrow = 1L), col = cols, breaks = breaks, axes = FALSE,
                  xlab = "", ylab = "", useRaster = FALSE)
  graphics::axis(4, las = 1, cex.axis = 0.8, col = pal$soft, col.axis = pal$ink)
  graphics::box(col = pal$soft)
  graphics::mtext(if (identical(type, "power")) "Power" else surf_scale_label("interaction", null_model),
                  side = 4, line = 2.6, cex = 0.75, col = pal$ink)
  invisible(p)
}
