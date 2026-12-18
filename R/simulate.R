#' Simulate experiments to estimate power and type I error
#'
#' Simulates experiments with the treatment combinations, the replication and
#' the sampling times of a planned design, from effects of the stressors that
#' you set, and analyses each one as the real data would be analysed:
#' [fit_responses()], then [estimate_interactions()]. For each contrast set,
#' sampling time, null model and estimand it returns how often an interaction
#' was detected: the type I error when the null model holds, the power when it
#' does not and, with an equivalence `margin`, how often each verdict of
#' [classify_interactions()] was reached. Before the experiment, it tells how
#' many replicates and samplings a design needs, which combinations of levels
#' to include and how large an interaction it can detect.
#'
#' @param data The planned layout: a data frame with one row per observation
#'   (each experimental unit, or each subsample of a unit, at each sampling
#'   time) and the columns of the design, without responses; the data given
#'   to [describe_design()].
#' @param design The output of [describe_design()] for `data`. Designs with
#'   problems are not simulated.
#' @param control_mean Mean response in the control (every stressor at its
#'   control level), on the scale of the response: individuals per sample, a
#'   biomass or, for `"binomial"` and `"beta-binomial"`, a probability (with
#'   `sensitivity = TRUE`, the probability of the complement: survival when
#'   the response is mortality). Either a positive number, or a data frame
#'   with a column `control_mean`
#'   and one or more of the `time` and `by` columns of the design, with one
#'   row for each of their values (or combinations of values) in the design:
#'   for a control that changes over time or among groups. A column left out
#'   means the same mean at all its values.
#' @param effects Named list with, for each stressor of the design, its
#'   effect alone: the mean response with that stressor alone (the others at
#'   their control) relative to the control mean (1 = no effect, 0.6 = 40%
#'   lower, 1.5 = 50% higher). Each element is one of:
#'   * a numeric vector named by level, with a value for every level other
#'     than the control, e.g. `c(high = 0.6)`: the same effect at every
#'     sampling time and in every `by` group;
#'   * for numeric levels, a function of the dose (the level minus the
#'     control level) that returns it, such as `function(x) 1 / (1 + (x /
#'     10)^2)` (log-logistic with an EC50 of 10 and slope 2). A function
#'     gives the effect at any dose, which concentration addition needs as
#'     `truth`, and at the doses of a mixture that were not tested alone (ray
#'     designs). Besides the dose, it may take arguments named after the
#'     `time` and `by` columns of the design, which receive the sampling time
#'     and the group, for dose-responses that change over time or among
#'     groups, e.g. `function(x, day) 1 / (1 + (x / ec50[as.character(day)])^2)`;
#'   * a data frame with columns `level` and `effect` and one or more of the
#'     `time` and `by` columns, for effects that change over time or among
#'     groups: one row per level other than the control and value (or
#'     combination of values) of those columns.
#'
#'   Before a stressor is applied (the `baseline` times of [describe_design()])
#'   its effect is 1, and a data frame has no rows for those times. With
#'   `sensitivity = TRUE` and a proportion, these are the effects on its
#'   complement (survival).
#' @param family Distribution of the simulated responses: `"gaussian"`,
#'   `"poisson"`, `"negative.binomial"`, `"gamma"`, `"lognormal"`,
#'   `"tweedie"`, `"binomial"` or `"beta-binomial"`. Its parameters go in
#'   `parameters`.
#' @param parameters Named list with the parameters of `family` (see
#'   "Distributions"): `sd` (gaussian), `size` (negative binomial), `cv`
#'   (gamma and lognormal), `phi` and `power` (Tweedie), `trials` (binomial)
#'   or `trials` and `phi` (beta-binomial). Poisson needs none.
#' @param sensitivity If `TRUE`, an increase in the simulated response means
#'   sensitivity (mortality, damage) rather than tolerance, and it is analysed
#'   with `sensitivity` in [estimate_interactions()]. Default `FALSE`. For a
#'   proportion (`"binomial"` and `"beta-binomial"`), the null models apply to
#'   its complement, as in [estimate_interactions()]: `control_mean`,
#'   `effects`, `deviation` and `deviation_weights` describe the complement
#'   (survival, when the response is mortality) and the simulated responses
#'   are its complement (dead out of `trials`). For other responses, only the
#'   additive null model applies (`truth` and `null_models` must be `"AD"`):
#'   the effects are increases (values above 1) and a positive deviation is
#'   a combination above the additive expectation (more damage).
#' @param deviation Numeric vector with the deviations from `truth` to
#'   simulate, each one a scenario, as a share of the control mean (of the
#'   same sampling time and `by` group): a combination of two or more
#'   stressors has the mean that `truth` expects from the stressors alone
#'   plus `deviation` times its weight in `deviation_weights` (1 by default)
#'   times the control mean. `0` simulates no interaction; `-0.2` a
#'   combination 20% of the control below the expectation (a synergism when
#'   the stressors lower the response). With the default weights it is the
#'   quantity of the relative deviation (`relative`) and of the `margin` of
#'   [estimate_interactions()]. No default: which deviation matters is a
#'   scientific decision.
#' @param deviation_weights Which combinations of two or more stressors
#'   deviate from `truth`, and by how much of `deviation`: `NULL` (default)
#'   for all of them, at every sampling time and in every `by` group, by the
#'   whole `deviation`; a data frame with a numeric column `weight` and one
#'   or more of the stressor, `time` and `by` columns, whose rows give the
#'   weight of the combinations, times and groups that match them
#'   (combinations that match no row do not deviate); or a function that
#'   takes the table of the combinations of two or more stressors at each
#'   sampling time and group (their stressor, `time` and `by` columns,
#'   `n_stressed` and `expected`, the relative response that `truth`
#'   expects) and returns their weights. With weights other than 0 and 1 the
#'   relative deviation of a combination is `deviation` times its weight.
#' @param truth Null model by which the effects of the stressors alone
#'   combine in the simulated data: `"AD"`, `"MU"`, `"BL"`, `"DO"`, `"SAM"`
#'   or `"CA"` (see "How the data are generated"). Default: the first of
#'   `null_models`.
#' @param null_models Null models with which every experiment is analysed,
#'   as in [estimate_interactions()]. Default `"AD"`.
#' @param margin `NULL` (default) or the equivalence margin given to
#'   [estimate_interactions()]: with it, the share of the experiments that
#'   reach each verdict is reported too.
#' @param alpha Significance level applied to the adjusted p-values, as in
#'   [classify_interactions()]. Default 0.05.
#' @param n_experiments Number of experiments simulated in each scenario.
#'   Default 200: a rate near 5% then has a Monte Carlo standard error of
#'   about 1.5 percentage points, and one near 80% of about 3.
#' @param random_sd `NULL` (default) or a named numeric vector with the
#'   standard deviations of random intercepts, on the scale of the link
#'   function (see "Distributions"): for the experimental units, named after
#'   the `unit` column of the design (variation shared by the subsamples and
#'   by the samplings of a unit), and for each `groups` column (blocks, rooms,
#'   whole plots).
#' @param time_correlation `NULL` (default) or, in a design with sampling
#'   times, a number from 0 to 1 (1 excluded): the correlation between the
#'   random effects of a unit at two consecutive sampling times, which then
#'   follow a first-order autoregressive process over the times (correlation
#'   `time_correlation^k` at k times apart; the times are treated as equally
#'   spaced), with the standard deviation of the unit in `random_sd` at each
#'   time. With `NULL` the random intercept of a unit is the same at every
#'   time (the structure that [fit_responses()] fits by default).
#' @param families,residual_checks Passed to [fit_responses()]. With
#'   `families = NULL` (default), the candidate distributions are those
#'   [fit_responses()] chooses from the values of each response, as with
#'   real data. `residual_checks = FALSE` (default) skips the DHARMa checks,
#'   which take most of the time of a fit; `TRUE` needs DHARMa 0.5.1 or
#'   later.
#' @param fit_args,estimate_args Named lists of further arguments for
#'   [fit_responses()] (such as `time_structure`, `dispersion` or `random`)
#'   and for [estimate_interactions()] (such as `inference`, `n_sim`,
#'   `p_adjust`, `overall`, `curve` or `sam_shape`). The arguments that
#'   `simulate_design()` sets (the data, responses, design, null models,
#'   margin, sensitivity, seeds and progress) cannot be given here.
#' @param cores Number of R processes that analyse the experiments: 1
#'   (default) analyses them in this session; more start that many
#'   background R sessions (which need must installed) and analyse batches
#'   of 20 experiments in parallel. The simulated data and the seeds of each
#'   batch are drawn first, in order, so the results do not depend on
#'   `cores`.
#' @param seed `NULL` (default) or a whole number. The simulation runs with
#'   this seed through [withr::with_seed()], which restores the random number
#'   state of the session afterwards. With `NULL`, a seed is drawn from the
#'   session's random number stream; either way it is stored in
#'   `settings$seed`, so the simulation can be repeated exactly.
#' @param quiet If `FALSE` (default), a message reports the progress of the
#'   simulation.
#'
#' @return An object of class `must_simulation`, a list with:
#'   * `results`: one row per scenario, null model, contrast set, sampling
#'     time and estimand: `deviation` (the scenario), `truth`, `null_model`,
#'     `context` and the `by` columns, `time` (`NA` without sampling times,
#'     `"overall"` for the average over times), `set_id`, `order`,
#'     `stressors`, `levels`, `background`, `estimand`, `true_estimate` and
#'     `true_relative` (the interaction and its relative deviation computed
#'     from the true means, on the scales of [estimate_interactions()]; `NA`
#'     when the truth does not define them), `quantity` (`"type I error"`
#'     when the true interaction is zero, `"power"` otherwise),
#'     `n_experiments` (experiments simulated), `n_estimated` (those in which
#'     the interaction was tested), `detected` (share of them with an
#'     adjusted p-value below `alpha`), `detected_mc_se` (its Monte Carlo
#'     standard error), `detected_positive` and `detected_negative` (detected
#'     with a positive or a negative estimate), `mean_estimate`, `bias`
#'     (mean estimate minus the true one), `coverage` (share of the
#'     confidence intervals that contain the true interaction), `resolution`
#'     (median half-width of the intervals of the relative deviation: a
#'     deviation of this size is detected in about half of the experiments),
#'     `exaggeration` and `wrong_sign` (when the true interaction is not zero:
#'     the mean of |estimate| / |true interaction| among the interactions
#'     detected, and the share of them with the sign opposite to the true one,
#'     the type M and type S errors of Gelman & Carlin 2014) and, with a
#'     `margin`, `equivalent`, `negligible`, `deviation_verdict` and
#'     `inconclusive` (shares of each verdict).
#'   * `experiments`: one row per simulated experiment, null model, set,
#'     time and estimand, with the estimates of [estimate_interactions()]
#'     (`estimate`, `lower`, `upper`, `relative`, `relative_lower`,
#'     `relative_upper`, `resolution`, `p_value`, `p_adjusted`,
#'     `p_equivalence_adjusted`, `status`), the `family` selected by
#'     [fit_responses()], whether the interaction was `detected` and its
#'     `verdict`.
#'   * `truth`: the true mean of every treatment combination (in each `by`
#'     group and at each sampling time) in each scenario, with the number of
#'     units observed (`n_units`), the stressors away from their control and
#'     already applied (`n_stressed`), the `control_mean`, `expected` (the
#'     response relative to the control that `truth` expects from the
#'     stressors alone), the `weight` of the deviation (0 for fewer than two
#'     stressors), with `sensitivity = TRUE` for a proportion the
#'     `complement` on which the null models apply (to which `control_mean`,
#'     `expected` and `weight` refer), and `mean`.
#'   * `design`, `settings` (the arguments, the seed and the versions of
#'     must, R and glmmTMB) and `diagnostics` (`failed`: experiments whose
#'     model could not be fitted, with the reason; `families`: how often each
#'     distribution was selected; `elapsed`: seconds spent analysing each
#'     scenario, added over the processes of `cores`).
#'
#' @details
#' **How the data are generated.** The mean of a stressor alone is the
#' control mean times its effect in `effects`. A combination of two or more
#' stressors, with effects w_i (relative to the control), has the mean of the
#' control times the relative response that `truth` expects, plus `deviation`
#' times its weight times the control mean:
#'
#' * `"AD"`: 1 + sum(w_i - 1) (the effects add up in response units).
#' * `"MU"` and `"BL"`: prod(w_i) (relative effects multiply; the same
#'   generating rule).
#' * `"DO"`: min(w_i) (the combination is as low as its strongest stressor;
#'   effects must not raise the response).
#' * `"SAM"`: the survival that the stress addition model of Liess et al.
#'   (2016) predicts from the w_i, with the shape `sam_shape` of
#'   `estimate_args` (3.2 by default).
#' * `"CA"`: the response w at which the doses x_i of the mixture add up to
#'   one toxic unit, sum(x_i / D_i(w)) = 1, with D_i(w) the dose of stressor
#'   i alone that gives w (from the functions in `effects`; a stressor that
#'   never lowers the response to w adds nothing).
#'
#' The control mean, the effects and the weights may change with the
#' sampling time and the `by` group; at each time only the stressors already
#' applied act. A scenario with `deviation = 0` therefore follows `truth`
#' exactly, and the share of experiments in which an interaction is detected
#' under that null model is its type I error. Analysed with another null
#' model, the same data usually deviate from it (the multiplicative
#' expectation is not the additive one), and that share is a power:
#' `results` gives the true interaction under every null model analysed,
#' computed from the true means with the formulas of
#' [estimate_interactions()], and `quantity` says which rate each row is.
#' The pure interactions of three or more stressors are also computed from
#' the true means: when every combination deviates by the same amount, the
#' pure interaction is not zero (give `deviation_weights` to simulate, for
#' instance, a deviation of the three-stressor combination alone). The
#' averages over sampling times (`time = "overall"`) are the averages of the
#' true interactions at each time, as in [estimate_interactions()]; with
#' `inference = "resampling"`, whose test over all times is that there is no
#' interaction at any time, they count as a type I error only when the
#' interaction is zero at every time. Under concentration addition the true
#' interaction needs the functions of `effects` (it is `NA` with values by
#' level) and a reference at the control (`background = "control"` in
#' [describe_design()]).
#'
#' **Responses whose increase means sensitivity.** With `sensitivity = TRUE`
#' and a proportion, such as the dead individuals out of `trials`, the null
#' models describe how the complement (the survivors) responds, as
#' [estimate_interactions()] does with `sensitivity`: give the survival of
#' the control and the survival with each stressor alone relative to it (an
#' insecticide that raises mortality from 10% to 40% has an effect of 0.6 /
#' 0.9 = 0.67), and a deviation as a share of the control survival (-0.1: a
#' combination whose survival falls below the expectation by 10% of the
#' control survival, a synergism). The experiments are simulated as dead out of
#' `trials` and analysed through their complement, so `true_relative`,
#' `margin` and the estimates are on the scale of survival.
#'
#' @section Distributions:
#' The random intercepts of `random_sd` are added to the mean on the scale
#' of the link function, as in the models of [fit_responses()].
#'
#' | `family` | Parameters | Variance | Link |
#' |---|---|---|---|
#' | `"gaussian"` | `sd` | `sd^2` | identity |
#' | `"poisson"` | none | mu | log |
#' | `"negative.binomial"` | `size` | mu + mu^2 / `size` | log |
#' | `"gamma"` | `cv` | (`cv` mu)^2 | log |
#' | `"lognormal"` | `cv` | (`cv` mu)^2 | log |
#' | `"tweedie"` | `phi`, `power` (1 to 2) | `phi` mu^`power` | log |
#' | `"binomial"` | `trials` | `trials` mu (1 - mu) | logit |
#' | `"beta-binomial"` | `trials`, `phi` | binomial times 1 + (`trials` - 1) / (`phi` + 1) | logit |
#'
#' Binomial responses count successes (survivors) out of `trials`
#' individuals; their mean is a probability, and the models of
#' [fit_responses()] get `trials`. `trials` is a whole number or the name of
#' a column of `data` with the individuals of each observation. Tweedie
#' responses are compound Poisson-gamma (densities or biomass with zeros).
#'
#' @section What is counted:
#' Each simulated experiment is analysed with [fit_responses()] and
#' [estimate_interactions()] with the settings given, and an interaction is
#' detected when its p-value, adjusted across the contrast sets and sampling
#' times of that experiment as in the real analysis, is below `alpha` (the
#' code `"+"` or `"-"` of [classify_interactions()]). Rates are shares of
#' the experiments in which the interaction was tested (`n_estimated`):
#' experiments whose model failed, or whose interaction could not be
#' estimated, are left out and counted in `diagnostics` and `n_estimated`.
#' With a `margin`, the verdicts are those of [classify_interactions()].
#'
#' By default the distribution of each experiment is chosen as
#' [fit_responses()] would choose it, without the residual checks: the
#' simulated rates then include the effect of that choice (for example, a
#' Poisson model selected for overdispersed counts). Give `families` to
#' analyse with a fixed distribution.
#'
#' @section Choosing a design:
#' Simulate each candidate design (more replicates, more levels, other
#' combinations, more samplings) with the same effects and compare their
#' rates. The interaction of a 2 x 2 factorial has twice the standard error
#' of the average effect of each stressor, so it needs far more replicates;
#' spreading the same units over more combinations answers how the
#' interaction changes with the levels, but estimates each combination less
#' precisely. Repeated samplings of the same units estimate the average
#' interaction over time (`"overall"`) better than one sampling when the
#' units vary independently of time (`random_sd`), but less so when their
#' random effects are strongly correlated over time (`time_correlation`).
#'
#' @section Computing time:
#' Each experiment is a model fit and its estimates: a fraction of a second
#' for a 2 x 2 factorial with the default settings, more with many
#' combinations, sampling times or candidate distributions. glmmTMB before
#' version 1.1.12 runs a full garbage collection before each fit, which
#' makes the simulation several times slower (a message says so); update it.
#' Fixed `families` avoid fitting several candidates, `estimate_args =
#' list(inference = "delta")` is faster than the default simulation (not
#' with `"DO"`), especially under concentration addition, a smaller `n_sim`
#' in `estimate_args` shortens the default simulation, and `cores` analyses
#' batches of experiments in parallel.
#'
#' @section Assumptions:
#' * Without `deviation_weights`, all the combinations of two or more
#'   stressors deviate from `truth` by the same share of the control mean.
#' * Observations are independent given the random intercepts of
#'   `random_sd` (and, with `time_correlation`, the autoregressive random
#'   effects of the units).
#' * Without `sensitivity`, an increase in the simulated response means
#'   tolerance (survival, abundance), as the null models other than AD
#'   assume.
#'
#' @references
#' Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
#' type S (sign) and type M (magnitude) errors. *Perspectives on
#' Psychological Science*, 9(6), 641–651. \doi{10.1177/1745691614551642}
#'
#' Liess, M., Foit, K., Knillmann, S., Schäfer, R. B., & Liess, H.-D. (2016).
#' Predicting the synergy of multiple stress effects. *Scientific Reports*,
#' 6, 32965. \doi{10.1038/srep32965}
#'
#' Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
#' J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B. (2025).
#' Hypothesis-driven research on multiple stressors: An analytical framework
#' for stressor interactions. *Ecology and Evolution*, 15, e71959.
#' \doi{10.1002/ece3.71959}
#'
#' @seealso [plot.must_simulation()] to draw the rates, [plan_units()] to
#'   compare numbers of units and [design_analysis()] for the same quantities
#'   from the estimates of an experiment.
#'
#' @examples
#' # A 2 x 2 factorial with five jars per combination
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:5, stringsAsFactors = FALSE)
#' jars$jar <- seq_len(nrow(jars))
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar")
#'
#' # Biomass with a coefficient of variation of 20%; high salinity alone
#' # lowers it by 40% and warming alone by 20%. Under the multiplicative null
#' # model, how often is no interaction (deviation 0) wrongly flagged, and how
#' # often is a combination 20% of the control below the expectation found?
#' # (3 experiments per scenario only show the output; use 200 or more)
#' sim <- simulate_design(jars, design, control_mean = 10,
#'   effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = c(0, -0.2),
#'   null_models = "MU", families = list(gamma = stats::Gamma("log")),
#'   n_experiments = 3, seed = 1, quiet = TRUE)
#' sim
#' \donttest{
#' # More experiments, and the additive null model as well
#' sim <- simulate_design(jars, design, control_mean = 10,
#'   effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = c(-0.2, 0),
#'   null_models = c("MU", "AD"), families = list(gamma = stats::Gamma("log")),
#'   n_experiments = 30, seed = 1, quiet = TRUE)
#' sim$results[, c("deviation", "null_model", "true_relative", "quantity",
#'                 "detected")]
#' plot(sim)
#'
#' # The same jars sampled before the stressors (day 0) and on days 7 and 21:
#' # salinity acts more with time, the control grows, and the jars differ
#' # (random intercepts) with a correlation of 0.6 between consecutive days
#' days <- merge(jars, data.frame(day = c(0, 7, 21)))
#' timed <- describe_design(days, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"), unit = "jar",
#'   time = "day", baseline = 0)
#' sim <- simulate_design(days, timed,
#'   control_mean = data.frame(day = c(0, 7, 21), control_mean = c(8, 10, 14)),
#'   effects = list(
#'     salinity = data.frame(level = "high", day = c(7, 21), effect = c(0.8, 0.5)),
#'     warming = c(yes = 0.8)),
#'   family = "gamma", parameters = list(cv = 0.2), deviation = -0.15,
#'   null_models = "MU", random_sd = c(jar = 0.2), time_correlation = 0.6,
#'   families = list(gamma = stats::Gamma("log")), n_experiments = 20,
#'   seed = 1, quiet = TRUE)
#' sim$results[, c("time", "true_relative", "detected")]
#' }
#' @export
simulate_design <- function(data, design, control_mean, effects, family, parameters = list(),
                            sensitivity = FALSE, deviation, deviation_weights = NULL,
                            truth = NULL,
                            null_models = "AD", margin = NULL, alpha = 0.05,
                            n_experiments = 200L, random_sd = NULL, time_correlation = NULL,
                            families = NULL, residual_checks = FALSE, fit_args = list(),
                            estimate_args = list(), cores = 1L, seed = NULL, quiet = FALSE) {
  check_data_frame(data, allow_empty = FALSE)
  data <- as_plain_data_frame(data)
  check_design_object(design)
  null_models_given <- if (inherits(null_models, "must_null_models")) {
    null_models$null_models
  } else {
    null_models
  }
  spec <- design$spec
  problems <- design$checks[design$checks$severity == "problem", , drop = FALSE]
  if (nrow(problems) > 0L) {
    abort_input(paste(
      "The design has problems that make the model invalid; fix them first:",
      paste0("\n* ", problems$message, collapse = "")
    ))
  }
  frame <- design_model_frame(data, design)
  family <- sim_check_family(family)
  parameters <- sim_check_parameters(parameters, family, data)
  check_flag(sensitivity)
  # Proportions whose increase means sensitivity are analysed through their
  # complement (1 - p), as estimate_interactions() does.
  complement <- sensitivity && family %in% sim_binomial_families()
  if (missing(deviation)) {
    abort_input(paste(
      "`deviation` is required: the deviations from the null model to simulate, as a",
      "share of the control mean (0 for no interaction, e.g. c(0, -0.2))."
    ))
  }
  deviation <- sim_check_deviation(deviation)
  if (inherits(null_models, "must_null_models")) {
    null_models <- null_models$null_models
  }
  null_models <- check_null_models(null_models)
  # In the order given (check_null_models() puts them in a fixed order): the
  # first one is the default truth, and the results follow that order.
  null_models <- intersect(null_models_given, null_models)
  truth <- if (is.null(truth)) null_models[[1L]] else truth
  check_choice(truth, c("AD", "MU", "BL", "DO", "SAM", "CA"))
  if (sensitivity && !complement && (!identical(truth, "AD") || !all(null_models == "AD"))) {
    abort_input(paste(
      "When an increase in a response that is not a proportion means sensitivity, only",
      "the additive null model applies (MU, DO, BL, SAM and CA assume that an increase",
      "means tolerance): use `truth = \"AD\"` and `null_models = \"AD\"`, or simulate a",
      "response where higher means better."
    ))
  }
  check_number(margin, lower = 0, include_lower = FALSE, allow_null = TRUE)
  check_number(alpha, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  check_number(n_experiments, lower = 1)
  if (n_experiments != round(n_experiments)) {
    abort_input("`n_experiments` must be a whole number.")
  }
  n_experiments <- as.integer(n_experiments)
  random_sd <- sim_check_random_sd(random_sd, spec)
  time_correlation <- sim_check_time_correlation(time_correlation, spec, random_sd)
  check_flag(residual_checks)
  if (residual_checks) {
    check_installed(
      "DHARMa",
      "run the residual checks (or set `residual_checks = FALSE` to skip them)",
      version = dharma_version
    )
  }
  fit_args <- sim_check_args(fit_args, "fit_args", c("data", "responses", "design", "trials",
                                                     "families", "residual_checks", "seed",
                                                     "quiet"))
  estimate_args <- sim_check_args(estimate_args, "estimate_args",
                                  c("fit", "null_models", "margin", "seed", "sensitivity"))
  cores <- sim_check_cores(cores)
  check_seed(seed)
  check_flag(quiet)
  sam_shape <- if (is.null(estimate_args$sam_shape)) 3.2 else estimate_args$sam_shape
  check_number(sam_shape, lower = 0, include_lower = FALSE, arg = "estimate_args$sam_shape")
  overall <- if (is.null(estimate_args$overall)) TRUE else isTRUE(estimate_args$overall)
  setup <- sim_setup(data, design, frame, control_mean, effects, deviation, deviation_weights,
                     truth, family, sam_shape, complement)
  sim_check_means(setup$truth, family, random_sd, spec)
  true_values <- sim_true_values(design, setup, truth, deviation, null_models, sam_shape,
                                 overall)
  random <- sim_random_structure(frame, spec, random_sd, time_correlation)
  responses_prefix <- sim_response_prefix(names(data))
  trials_col <- NULL
  if (family %in% sim_binomial_families()) {
    trials_col <- sim_trials_column(names(data), responses_prefix)
    data[[trials_col]] <- parameters$trials_values
  }
  seed_given <- !is.null(seed)
  seed <- resolve_seed(seed)
  # The data and the seeds of every batch are drawn first, in order, so that
  # the results do not depend on how the batches are analysed (`cores`).
  jobs <- withr::with_seed(seed, sim_draw_jobs(deviation, setup, frame, family, parameters,
                                               random_sd, random, n_experiments))
  shared <- list(
    data = data, design = design, prefix = responses_prefix, trials_col = trials_col,
    null_models = null_models, margin = margin, alpha = alpha, families = families,
    residual_checks = residual_checks, fit_args = fit_args, estimate_args = estimate_args,
    sensitivity = sensitivity, digits = nchar(as.character(n_experiments))
  )
  if (!quiet) {
    sim_message_glmmtmb()
  }
  analysed <- sim_analyse_jobs(jobs, shared, cores, deviation, n_experiments, quiet)
  experiments <- bind_rows_base(lapply(analysed, `[[`, "experiments"),
                                template = sim_empty_experiments(spec$by))
  results <- sim_summarise(experiments, true_values, design, setup$places, deviation,
                           null_models, truth, n_experiments, has_margin = !is.null(margin),
                           overall = overall,
                           resampling = identical(estimate_args$inference, "resampling"))
  scenario <- vapply(analysed, `[[`, integer(1), "scenario")
  selected <- unlist(lapply(analysed, function(a) {
    stats::setNames(a$selected, rep(as.character(a$scenario), length(a$selected)))
  }))
  structure(
    list(
      results = results,
      experiments = experiments,
      truth = setup$truth,
      design = design,
      settings = list(
        control_mean = control_mean,
        effects = setup$effects$given,
        family = family,
        parameters = parameters[setdiff(names(parameters), "trials_values")],
        sensitivity = sensitivity,
        deviation = deviation,
        deviation_weights = deviation_weights,
        truth = truth,
        null_models = null_models,
        margin = margin,
        alpha = alpha,
        n_experiments = n_experiments,
        random_sd = random_sd,
        time_correlation = time_correlation,
        families = if (is.null(families)) {
          NULL
        } else {
          vapply(families, function(f) f$family, character(1))
        },
        residual_checks = residual_checks,
        fit_args = fit_args,
        estimate_args = estimate_args,
        sam_shape = sam_shape,
        cores = cores,
        seed = seed,
        seed_given = seed_given,
        versions = analysis_versions("glmmTMB")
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
    class = "must_simulation"
  )
}

# Distributions -----------------------------------------------------------------

sim_families <- function() {
  c("gaussian", "poisson", "negative.binomial", "gamma", "lognormal", "tweedie",
    "binomial", "beta-binomial")
}

sim_binomial_families <- function() {
  c("binomial", "beta-binomial")
}

# Parameters of each family: the names `parameters` must have.
sim_family_parameters <- function(family) {
  switch(family,
         gaussian = "sd", poisson = character(), negative.binomial = "size",
         gamma = "cv", lognormal = "cv", tweedie = c("phi", "power"),
         binomial = "trials", "beta-binomial" = c("trials", "phi"))
}

sim_check_family <- function(family, call = sys.call(-1)) {
  check_choice(family, sim_families(), call = call)
  family
}

sim_check_parameters <- function(parameters, family, data, call = sys.call(-1)) {
  if (!is.list(parameters) || (length(parameters) > 0L && is.null(names(parameters))) ||
      any(!nzchar(names(parameters)))) {
    abort_input("`parameters` must be a named list, e.g. `list(size = 2)`.", call = call)
  }
  needed <- sim_family_parameters(family)
  missing_ones <- setdiff(needed, names(parameters))
  extra <- setdiff(names(parameters), needed)
  if (length(missing_ones) > 0L || length(extra) > 0L) {
    abort_input(sprintf(
      "The %s family needs %s in `parameters`%s.",
      family,
      if (length(needed) == 0L) "nothing" else format_items(quote_items(needed), max = Inf),
      if (length(extra) > 0L) {
        sprintf(", not %s", format_items(quote_items(extra), max = Inf))
      } else {
        ""
      }
    ), call = call)
  }
  positive <- intersect(c("sd", "size", "cv", "phi"), needed)
  for (p in positive) {
    check_number(parameters[[p]], lower = 0, include_lower = FALSE,
                 arg = paste0("parameters$", p), call = call)
  }
  if ("power" %in% needed) {
    check_number(parameters$power, lower = 1, upper = 2, include_lower = FALSE,
                 include_upper = FALSE, arg = "parameters$power", call = call)
  }
  if ("trials" %in% needed) {
    trials <- parameters$trials
    values <- if (is.character(trials)) {
      check_string(trials, arg = "parameters$trials", call = call)
      check_columns(data, c("parameters$trials" = trials), call = call)
      data[[trials]]
    } else {
      check_number(trials, lower = 1, arg = "parameters$trials", call = call)
      rep(trials, nrow(data))
    }
    if (!is.numeric(values) || anyNA(values) || any(values < 1) ||
        any(abs(values - round(values)) > sqrt(.Machine$double.eps))) {
      abort_input(
        "`parameters$trials` must give a whole number of at least 1 for every observation.",
        call = call
      )
    }
    parameters$trials_values <- round(values)
  }
  parameters
}

# Link function on whose scale random intercepts are added.
sim_link <- function(family) {
  if (identical(family, "gaussian")) {
    list(fun = identity, inv = identity)
  } else if (family %in% sim_binomial_families()) {
    list(fun = stats::qlogis, inv = stats::plogis)
  } else {
    list(fun = log, inv = exp)
  }
}

# Draws of the response: `mu` is a matrix of means (observations x
# experiments) and `trials` the individuals of each observation.
sim_draw <- function(mu, family, parameters, trials = NULL) {
  n <- length(mu)
  y <- switch(
    family,
    gaussian = stats::rnorm(n, mu, parameters$sd),
    poisson = stats::rpois(n, mu),
    negative.binomial = stats::rnbinom(n, size = parameters$size, mu = mu),
    gamma = stats::rgamma(n, shape = 1 / parameters$cv^2, scale = mu * parameters$cv^2),
    lognormal = {
      sdlog <- sqrt(log1p(parameters$cv^2))
      stats::rlnorm(n, meanlog = log(mu) - sdlog^2 / 2, sdlog = sdlog)
    },
    tweedie = sim_draw_tweedie(mu, parameters$phi, parameters$power),
    binomial = stats::rbinom(n, size = trials, prob = mu),
    "beta-binomial" = {
      phi <- parameters$phi
      p <- mu
      inside <- mu > 0 & mu < 1
      p[inside] <- stats::rbeta(sum(inside), mu[inside] * phi, (1 - mu[inside]) * phi)
      stats::rbinom(n, size = trials, prob = p)
    }
  )
  matrix(y, nrow = nrow(mu))
}

# Compound Poisson-gamma draws with mean mu, variance phi * mu^power (1 <
# power < 2): a Poisson number of gamma summands (Dunn & Smyth 2005).
sim_draw_tweedie <- function(mu, phi, power) {
  n <- length(mu)
  lambda <- mu^(2 - power) / (phi * (2 - power))
  shape <- (2 - power) / (power - 1)
  scale <- phi * (power - 1) * mu^(power - 1)
  count <- stats::rpois(n, lambda)
  y <- numeric(n)
  some <- count > 0
  y[some] <- stats::rgamma(sum(some), shape = count[some] * shape, scale = scale[some])
  y
}

# Inputs ------------------------------------------------------------------------------

sim_check_deviation <- function(deviation, call = sys.call(-1)) {
  if (!is.numeric(deviation) || length(deviation) == 0L || any(!is.finite(deviation))) {
    abort_input("`deviation` must be a numeric vector of finite values.", call = call)
  }
  if (anyDuplicated(deviation) > 0L) {
    abort_input("`deviation` must not repeat values.", call = call)
  }
  as.numeric(deviation)
}

sim_check_random_sd <- function(random_sd, spec, call = sys.call(-1)) {
  if (is.null(random_sd)) {
    return(NULL)
  }
  allowed <- c(spec$unit, spec$groups)
  if (!is.numeric(random_sd) || is.null(names(random_sd)) || anyNA(random_sd) ||
      any(!is.finite(random_sd)) || any(random_sd < 0) || anyDuplicated(names(random_sd)) > 0L ||
      !all(names(random_sd) %in% allowed)) {
    abort_input(sprintf(
      paste(
        "`random_sd` must be a named vector of non-negative standard deviations for",
        "%s."
      ),
      if (length(allowed) == 0L) {
        "the unit or groups columns of the design (this design has neither)"
      } else {
        format_items(quote_items(allowed), max = Inf)
      }
    ), call = call)
  }
  random_sd
}

sim_check_time_correlation <- function(time_correlation, spec, random_sd, call = sys.call(-1)) {
  if (is.null(time_correlation)) {
    return(NULL)
  }
  if (is.null(spec$time)) {
    abort_input(paste(
      "`time_correlation` needs sampling times: this design has no `time` (see",
      "describe_design())."
    ), call = call)
  }
  check_number(time_correlation, lower = 0, upper = 1, include_upper = FALSE,
               arg = "time_correlation", call = call)
  if (is.null(random_sd) || !spec$unit %in% names(random_sd)) {
    abort_input(sprintf(
      paste(
        "`time_correlation` is the correlation over time of the random effects of the",
        "units: give their standard deviation in `random_sd`, e.g. `random_sd = c(%s = 0.2)`."
      ),
      spec$unit
    ), call = call)
  }
  time_correlation
}

sim_check_args <- function(args, arg, reserved, fun = "simulate_design()", call = sys.call(-1)) {
  if (!is.list(args) || (length(args) > 0L && (is.null(names(args)) || any(!nzchar(names(args)))))) {
    abort_input(sprintf("`%s` must be a named list.", arg), call = call)
  }
  taken <- intersect(names(args), reserved)
  if (length(taken) > 0L) {
    abort_input(sprintf(
      "`%s` cannot set %s: %s sets %s.",
      arg, format_items(quote_items(taken), max = Inf), fun,
      if (length(taken) == 1L) "it" else "them"
    ), call = call)
  }
  args
}

sim_check_cores <- function(cores, call = sys.call(-1)) {
  check_number(cores, lower = 1, arg = "cores", call = call)
  if (cores != round(cores)) {
    abort_input("`cores` must be a whole number.", call = call)
  }
  as.integer(cores)
}

# Places and values that change with them --------------------------------------
#
# A place is a `by` group (context) at a sampling time: the control mean, the
# effects of the stressors and which stressors were already applied may change
# from place to place.

# The places observed in the design, ordered by group and time: `context`,
# the `by` columns, `time` (as text; NA without sampling times), `key` and
# `row` (a row of `data` at that place, for the values as in `data`).
sim_places <- function(data, frame, design) {
  spec <- design$spec
  time <- as.character(frame$.time)
  key <- paste_key(frame$.context, time)
  first <- which(!duplicated(key))
  out <- data.frame(context = frame$.context[first], stringsAsFactors = FALSE)
  for (b in spec$by) {
    out[[b]] <- as.character(data[[b]][first])
  }
  out$time <- time[first]
  out$key <- key[first]
  out$row <- first
  time_levels <- if (is.factor(frame$.time)) levels(frame$.time) else character()
  ord <- order(match(out$context, unique(design$cells$context)), match(out$time, time_levels))
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# A value of a `time` or `by` column at place `i`, as in `data` (factors as
# text), for the functions of the dose that take it.
sim_place_value <- function(data, places, i, column) {
  value <- data[[column]][[places$row[[i]]]]
  if (is.factor(value)) as.character(value) else value
}

# Label of a place for messages: "day = 7, species = a".
sim_place_label <- function(places, i, spec) {
  parts <- character()
  if (!is.null(spec$time)) {
    parts <- sprintf("%s = %s", spec$time, places$time[i])
  }
  for (b in spec$by) {
    parts <- if (length(parts) == 0L) {
      sprintf("%s = %s", b, places[[b]][i])
    } else {
      paste(parts, sprintf("%s = %s", b, places[[b]][i]), sep = ", ")
    }
  }
  parts
}

# Text of a `time` or `by` column at each place.
sim_place_column <- function(places, column, spec) {
  if (identical(column, spec$time)) places$time else places[[column]]
}

# Matches the rows of a table given by `time` and `by` columns to places.
# `table` has the columns in `value_cols` plus some of the `time` and `by`
# columns; `extra` (optional) is one more key column of the table, matched to
# `extra_values` (one vector per place x value pair). Returns, for each row of
# `targets` (a data frame with `place` and, with `extra`, `extra`), the row of
# `table` that matches it (NA if none).
sim_match_places <- function(table, arg, value_cols, places, spec, targets, extra = NULL,
                             call = sys.call(-1)) {
  keys <- c(spec$time, spec$by)
  absent <- setdiff(c(value_cols, extra), names(table))
  if (length(absent) > 0L) {
    abort_input(sprintf("`%s` needs the column%s %s.", arg, if (length(absent) > 1L) "s" else "",
                        format_items(quote_items(absent), max = Inf)), call = call)
  }
  other <- setdiff(names(table), c(value_cols, extra, keys))
  if (length(other) > 0L) {
    abort_input(sprintf(
      "`%s` can only have the columns %s%s; not %s.", arg,
      format_items(quote_items(c(value_cols, extra)), max = Inf),
      if (length(keys) > 0L) {
        sprintf(" and %s", format_items(quote_items(keys), max = Inf))
      } else {
        " (the design has no `time` or `by` columns)"
      },
      format_items(quote_items(other), max = Inf)
    ), call = call)
  }
  cols <- intersect(keys, names(table))
  for (cl in cols) {
    if (anyNA(table[[cl]])) {
      abort_input(sprintf("Column '%s' of `%s` has missing values.", cl, arg), call = call)
    }
  }
  key_cols <- c(extra, cols)
  if (length(key_cols) == 0L) {
    if (nrow(table) != 1L) {
      abort_input(sprintf(
        "Without `time` or `by` columns, `%s` must have a single row.", arg
      ), call = call)
    }
    return(rep(1L, nrow(targets)))
  }
  table_key <- do.call(paste_key, lapply(key_cols, function(cl) as.character(table[[cl]])))
  if (anyDuplicated(table_key) > 0L) {
    abort_input(sprintf("`%s` has more than one row for the same %s.", arg,
                        format_items(key_cols, max = Inf)), call = call)
  }
  target_key <- do.call(paste_key, c(
    if (is.null(extra)) list() else list(as.character(targets$extra)),
    lapply(cols, function(cl) sim_place_column(places, cl, spec)[targets$place])
  ))
  match(target_key, table_key)
}

sim_check_control_mean <- function(control_mean, places, spec, family, call = sys.call(-1)) {
  upper <- if (family %in% sim_binomial_families()) 1 else Inf
  if (!is.data.frame(control_mean)) {
    if (!is.numeric(control_mean) || length(control_mean) != 1L) {
      abort_input(paste(
        "`control_mean` must be a positive number, or a data frame with a column",
        "`control_mean` and the `time` or `by` columns along which it changes."
      ), call = call)
    }
    check_number(control_mean, lower = 0, include_lower = FALSE, upper = upper,
                 arg = "control_mean", call = call)
    return(rep(as.numeric(control_mean), nrow(places)))
  }
  table <- as_plain_data_frame(control_mean)
  targets <- data.frame(place = seq_len(nrow(places)))
  pos <- sim_match_places(table, "control_mean", "control_mean", places, spec, targets,
                          call = call)
  if (anyNA(pos)) {
    abort_input(sprintf(
      "`control_mean` has no value for %s.",
      format_items(vapply(which(is.na(pos)), function(i) sim_place_label(places, i, spec),
                          character(1)), max = 3L)
    ), call = call)
  }
  values <- table$control_mean[pos]
  if (!is.numeric(values) || any(!is.finite(values)) || any(values <= 0) || any(values > upper)) {
    abort_input(sprintf(
      "The values of `control_mean` must be positive%s.",
      if (is.finite(upper)) " probabilities (at most 1)" else " numbers"
    ), call = call)
  }
  as.numeric(values)
}

# The effects of the stressors alone at each place: `W`, for each stressor, a
# matrix (places x levels, control first) of relative responses, 1 at the
# places before the stressor is applied; `funs`, for each stressor given as a
# function of the dose, that function at each place (NULL where it is not
# applied); `applied`, places x stressors.
sim_check_effects <- function(effects, spec, truth, places, data, call = sys.call(-1)) {
  stressors <- spec$stressors
  if (!is.list(effects) || is.data.frame(effects) || is.null(names(effects)) ||
      any(!nzchar(names(effects))) || anyDuplicated(names(effects)) > 0L) {
    abort_input(paste(
      "`effects` must be a list named by stressor, e.g.",
      "`list(salinity = c(high = 0.6), warming = c(yes = 0.8))`."
    ), call = call)
  }
  absent <- setdiff(stressors, names(effects))
  unknown <- setdiff(names(effects), stressors)
  if (length(absent) > 0L || length(unknown) > 0L) {
    abort_input(sprintf(
      "`effects` must have one element for each stressor of the design (%s)%s%s.",
      format_items(quote_items(stressors), max = Inf),
      if (length(absent) > 0L) sprintf("; missing: %s", format_items(quote_items(absent), max = Inf)) else "",
      if (length(unknown) > 0L) sprintf("; not stressors: %s", format_items(quote_items(unknown), max = Inf)) else ""
    ), call = call)
  }
  baseline <- baseline_times(spec)
  applied <- matrix(TRUE, nrow(places), length(stressors), dimnames = list(NULL, stressors))
  for (s in stressors) {
    applied[, s] <- !(places$time %in% baseline[[s]])
  }
  several <- nrow(places) > 1L
  W <- list()
  funs <- list()
  is_function <- logical(0)
  for (s in stressors) {
    e <- effects[[s]]
    control <- spec$control[[s]]
    lv <- spec$levels[[s]]
    others <- setdiff(lv, control)
    M <- matrix(1, nrow(places), length(lv), dimnames = list(NULL, lv))
    fl <- vector("list", nrow(places))
    on <- which(applied[, s])
    if (is.function(e)) {
      doses <- suppressWarnings(as.numeric(lv)) - suppressWarnings(as.numeric(control))
      if (anyNA(doses)) {
        abort_input(sprintf(
          "The effect of '%s' is a function of the dose, but its levels are not numeric.", s
        ), call = call)
      }
      for (i in on) {
        f <- sim_bind_dose_function(e, s, places, i, spec, data, call)
        vals <- tryCatch(f(doses[match(others, lv)]), error = function(err) err)
        if (inherits(vals, "error") || !is.numeric(vals) || length(vals) != length(others) ||
            any(!is.finite(vals)) || any(vals < 0)) {
          abort_input(sprintf(
            paste(
              "The function given for '%s' must return one finite, non-negative relative",
              "response for each dose it is given (a vector of doses)%s."
            ), s,
            if (several) sprintf(" (at %s)", sim_place_label(places, i, spec)) else ""
          ), call = call)
        }
        M[i, others] <- vals
        fl[[i]] <- f
      }
      is_function[[s]] <- TRUE
    } else if (is.data.frame(e)) {
      M <- sim_effect_table(as_plain_data_frame(e), s, M, others, places, on, spec, baseline,
                            call)
      is_function[[s]] <- FALSE
    } else {
      if (!is.numeric(e) || is.null(names(e)) || anyNA(e) || any(!is.finite(e)) || any(e < 0)) {
        abort_input(sprintf(
          paste(
            "The effect of '%s' must be a numeric vector named by level, with finite",
            "non-negative relative responses, a function of the dose or a data frame."
          ), s
        ), call = call)
      }
      lack <- setdiff(others, names(e))
      extra <- setdiff(names(e), others)
      if (length(lack) > 0L || length(extra) > 0L) {
        abort_input(sprintf(
          "The effect of '%s' needs a value for each level other than its control (%s)%s%s.",
          s, format_items(quote_items(others), max = Inf),
          if (length(lack) > 0L) sprintf("; missing: %s", format_items(quote_items(lack), max = Inf)) else "",
          if (length(extra) > 0L) sprintf("; not levels: %s", format_items(quote_items(extra), max = Inf)) else ""
        ), call = call)
      }
      for (i in on) {
        M[i, others] <- unname(e[others])
      }
      is_function[[s]] <- FALSE
    }
    W[[s]] <- M
    funs[[s]] <- fl
  }
  if (identical(truth, "DO") && any(unlist(W, use.names = FALSE) > 1)) {
    abort_input(paste(
      "Under `truth = \"DO\"` the combination is as low as its strongest stressor:",
      "the effects of the stressors alone must not raise the response (all at most 1)."
    ), call = call)
  }
  if (identical(truth, "SAM") && any(unlist(W, use.names = FALSE) > 1)) {
    abort_input(paste(
      "Under `truth = \"SAM\"` each stressor exerts a general stress that reduces the",
      "response (Liess et al. 2016): the effects of the stressors alone must not raise it",
      "(all at most 1)."
    ), call = call)
  }
  list(W = W, funs = funs, is_function = is_function, given = effects, applied = applied)
}

# A function of the dose at place `i`: its arguments named after the `time`
# and `by` columns get their values there.
sim_bind_dose_function <- function(f, s, places, i, spec, data, call = sys.call(-1)) {
  formal <- formals(f)
  if (is.null(formal) || length(formal) <= 1L) {
    return(f)
  }
  allowed <- c(spec$time, spec$by)
  values <- list()
  for (a in setdiff(names(formal)[-1L], "...")) {
    if (a %in% allowed) {
      values[[a]] <- sim_place_value(data, places, i, a)
    } else if (identical(formal[[a]], quote(expr = ))) {
      abort_input(sprintf(
        paste(
          "The function given for '%s' has an argument '%s' without a default: besides",
          "the dose, its arguments can only be %s."
        ), s, a,
        if (length(allowed) == 0L) {
          "ones with defaults (the design has no `time` or `by` columns)"
        } else {
          sprintf("the `time` and `by` columns of the design (%s)",
                  format_items(quote_items(allowed), max = Inf))
        }
      ), call = call)
    }
  }
  if (length(values) == 0L) {
    return(f)
  }
  function(x) do.call(f, c(list(x), values))
}

# Effects of one stressor from a data frame with `level`, `effect` and some
# of the `time` and `by` columns.
sim_effect_table <- function(table, s, M, others, places, on, spec, baseline,
                             call = sys.call(-1)) {
  arg <- sprintf("effects$%s", s)
  if (!"level" %in% names(table)) {
    abort_input(sprintf("`%s` needs a column `level`.", arg), call = call)
  }
  table$level <- as.character(table$level)
  unknown <- setdiff(table$level, others)
  if (length(unknown) > 0L) {
    abort_input(sprintf(
      "`%s` has levels that are not levels of '%s' other than its control: %s.",
      arg, s, format_items(quote_items(unknown), max = 5L)
    ), call = call)
  }
  if (!"effect" %in% names(table) || !is.numeric(table$effect) ||
      any(!is.finite(table$effect)) || any(table$effect < 0)) {
    abort_input(sprintf(
      "`%s` needs a column `effect` with finite, non-negative relative responses.", arg
    ), call = call)
  }
  targets <- expand.grid(extra = others, place = on, stringsAsFactors = FALSE)
  pos <- sim_match_places(table, arg, "effect", places, spec, targets, extra = "level",
                          call = call)
  if (anyNA(pos)) {
    lack <- which(is.na(pos))
    abort_input(sprintf(
      "`%s` has no effect for %s.", arg,
      format_items(vapply(lack, function(k) {
        where <- sim_place_label(places, targets$place[[k]], spec)
        sprintf("level '%s'%s", targets$extra[[k]],
                if (length(where) == 1L && nzchar(where)) paste0(" at ", where) else "")
      }, character(1)), max = 3L)
    ), call = call)
  }
  unused <- setdiff(seq_len(nrow(table)), pos)
  if (length(unused) > 0L) {
    before <- !is.null(spec$time) && spec$time %in% names(table) &&
      any(as.character(table[[spec$time]][unused]) %in% baseline[[s]])
    abort_input(sprintf(
      "`%s` has %d row(s) that match no %s%s.", arg, length(unused),
      if (before) "time at which it acts" else "time or group of the design",
      if (before) {
        sprintf(paste(
          ": '%s' is not applied yet at its baseline times (%s), where its effect is 1;",
          "leave those rows out"
        ), s, format_items(quote_items(baseline[[s]]), max = 5L))
      } else {
        ""
      }
    ), call = call)
  }
  for (k in seq_len(nrow(targets))) {
    M[targets$place[[k]], targets$extra[[k]]] <- table$effect[[pos[[k]]]]
  }
  M
}

# Truth ------------------------------------------------------------------------------

# Relative response (to the control) that `truth` expects for a combination
# whose stressors away from control have relative responses `w` (and doses
# `x`, needed by CA).
sim_expected_relative <- function(w, truth, sam_shape, funs = NULL, x = NULL) {
  k <- length(w)
  if (k == 0L) {
    return(1)
  }
  if (k == 1L) {
    return(unname(w))
  }
  switch(truth,
         AD = 1 + sum(w - 1),
         MU = , BL = prod(w),
         DO = min(w),
         SAM = sam_expected(matrix(w, nrow = 1L), sam_shape),
         CA = sim_ca_relative(funs, x))
}

# Relative response of a mixture with doses `x` under concentration addition
# (Loewe), from the functions `funs` of the dose of each stressor alone: the
# w at which sum(x_i / D_i(w)) = 1, with D_i the inverse of function i (Inf
# when it never reaches w).
sim_ca_relative <- function(funs, x) {
  keep <- x > 0
  funs <- funs[keep]
  x <- x[keep]
  if (length(x) == 0L) {
    return(1)
  }
  floor_i <- vapply(funs, function(f) f(1e12), numeric(1))
  g <- function(w) {
    d <- vapply(funs, function(f) sim_inverse_dose(f, w), numeric(1))
    sum(x / d) - 1
  }
  low <- min(floor_i) + 1e-12
  high <- 1 - 1e-12
  if (g(low) >= 0) {
    return(low)
  }
  stats::uniroot(g, c(low, high), tol = 1e-12)$root
}

# Dose of a stressor alone at which its function of the dose reaches w: 0 if
# it is already below w at the smallest dose, Inf if it never goes down to w.
sim_inverse_dose <- function(f, w) {
  if (w >= f(1e-12)) {
    return(0)
  }
  if (w <= f(1e12)) {
    return(Inf)
  }
  10^stats::uniroot(function(t) f(10^t) - w, c(-12, 12), tol = 1e-12)$root
}

# What `truth` expects for a combination given by its levels (named
# character vector) at place `i`, from the stressors away from control that
# act there, and how many act.
sim_cell_expected <- function(levels, i, effects, spec, truth, sam_shape) {
  away <- spec$stressors[vapply(spec$stressors, function(s) {
    !identical(levels[[s]], spec$control[[s]]) && effects$applied[i, s]
  }, logical(1))]
  w <- vapply(away, function(s) effects$W[[s]][i, levels[[s]]], numeric(1))
  expected <- if (identical(truth, "CA") && length(away) >= 2L) {
    funs <- stats::setNames(lapply(away, function(s) effects$funs[[s]][[i]]), away)
    x <- vapply(away, function(s) {
      as.numeric(levels[[s]]) - as.numeric(spec$control[[s]])
    }, numeric(1))
    sim_check_decreasing(funs, x)
    sim_ca_relative(funs, x)
  } else {
    sim_expected_relative(w, truth, sam_shape)
  }
  list(expected = expected, n_stressed = length(away))
}

# Concentration addition needs dose-response functions that do not increase
# with the dose: checked on a grid around the doses of the mixture.
sim_check_decreasing <- function(funs, x, call = sys.call(-1)) {
  for (s in names(funs)) {
    grid <- exp(seq(log(x[[s]]) - log(1e4), log(x[[s]]) + log(1e4), length.out = 200L))
    v <- funs[[s]](grid)
    if (any(diff(v) > 1e-9 * max(1, abs(v)))) {
      abort_input(sprintf(
        paste(
          "Concentration addition needs a response that does not increase with the dose,",
          "but the function given for '%s' increases."
        ), s
      ), call = call)
    }
  }
  invisible()
}

# Places, control means, effects, the observed combinations at each place
# (`cells`: what `truth` expects and the weight of the deviation) and the
# table of true means.
sim_setup <- function(data, design, frame, control_mean, effects, deviation,
                      deviation_weights, truth, family, sam_shape, complement = FALSE,
                      call = sys.call(-1)) {
  spec <- design$spec
  places <- sim_places(data, frame, design)
  control <- sim_check_control_mean(control_mean, places, spec, family, call = call)
  effects <- sim_check_effects(effects, spec, truth, places, data, call = call)
  if (identical(truth, "CA") && any(!effects$is_function)) {
    abort_input(sprintf(
      paste(
        "`truth = \"CA\"` needs the effect of each stressor as a function of its dose,",
        "to find the doses alone that give each response; %s %s given by level."
      ),
      format_items(quote_items(names(effects$W)[!effects$is_function]), max = Inf),
      if (sum(!effects$is_function) == 1L) "is" else "are"
    ), call = call)
  }
  cells <- sim_cells(frame, design, places, effects, truth, sam_shape)
  cells$weight <- sim_check_weights(deviation_weights, cells, places, spec, data, call = call)
  list(places = places, control = control, effects = effects, cells = cells,
       complement = complement,
       truth = sim_truth_table(cells, control, deviation, spec, complement))
}

# One row per treatment combination observed at each place: `context`, the
# `by` columns, `time`, the stressor columns, `cell`, `place`, `n_units`,
# `n_stressed` (stressors away from control and applied) and `expected`.
sim_cells <- function(frame, design, places, effects, truth, sam_shape) {
  spec <- design$spec
  time <- as.character(frame$.time)
  key <- paste_key(frame$.context, time, frame$.cell)
  first <- which(!duplicated(key))
  out <- data.frame(context = frame$.context[first], stringsAsFactors = FALSE)
  for (b in spec$by) {
    out[[b]] <- as.character(frame[[b]][first])
  }
  out$time <- time[first]
  for (s in spec$stressors) {
    out[[s]] <- as.character(frame[[s]][first])
  }
  out$cell <- frame$.cell[first]
  out$place <- match(paste_key(out$context, out$time), places$key)
  units <- tapply(as.character(frame$.unit), key, function(u) length(unique(u)))
  out$n_units <- as.integer(units[key[first]])
  time_levels <- if (is.factor(frame$.time)) levels(frame$.time) else character()
  ord <- order(match(paste_key(out$context, out$cell),
                     paste_key(design$cells$context, design$cells$cell)),
               match(out$time, time_levels))
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  values <- lapply(seq_len(nrow(out)), function(r) {
    levels <- stats::setNames(vapply(spec$stressors, function(s) out[[s]][[r]], character(1)),
                              spec$stressors)
    sim_cell_expected(levels, out$place[[r]], effects, spec, truth, sam_shape)
  })
  out$n_stressed <- vapply(values, `[[`, integer(1), "n_stressed")
  out$expected <- vapply(values, `[[`, numeric(1), "expected")
  out
}

# Weight of the deviation of each row of `cells`: 0 for fewer than two
# stressors acting; for the others, from `deviation_weights`.
sim_check_weights <- function(deviation_weights, cells, places, spec, data, call = sys.call(-1)) {
  multi <- cells$n_stressed >= 2L
  weight <- numeric(nrow(cells))
  if (is.null(deviation_weights)) {
    weight[multi] <- 1
    return(weight)
  }
  if (is.function(deviation_weights)) {
    table <- cells[multi, intersect(c(spec$by, spec$stressors), names(cells)), drop = FALSE]
    if (!is.null(spec$time)) {
      value <- data[[spec$time]][places$row[cells$place[multi]]]
      table[[spec$time]] <- if (is.factor(value)) as.character(value) else value
    }
    table$n_stressed <- cells$n_stressed[multi]
    table$expected <- cells$expected[multi]
    rownames(table) <- NULL
    value <- tryCatch(deviation_weights(table), error = function(e) e)
    if (inherits(value, "error") || !is.numeric(value) || length(value) != sum(multi) ||
        any(!is.finite(value))) {
      abort_input(paste(
        "The function given in `deviation_weights` must return one finite weight for each",
        "row of the table it receives (the combinations of two or more stressors)."
      ), call = call)
    }
    weight[multi] <- as.numeric(value)
    return(weight)
  }
  if (!is.data.frame(deviation_weights)) {
    abort_input(paste(
      "`deviation_weights` must be NULL, a data frame with a column `weight` or a",
      "function of the combinations."
    ), call = call)
  }
  table <- as_plain_data_frame(deviation_weights)
  keys <- c(spec$stressors, spec$time, spec$by)
  if (!"weight" %in% names(table) || !is.numeric(table$weight) ||
      any(!is.finite(table$weight))) {
    abort_input("`deviation_weights` needs a numeric column `weight` of finite values.",
                call = call)
  }
  other <- setdiff(names(table), c("weight", keys))
  if (length(other) > 0L) {
    abort_input(sprintf(
      "`deviation_weights` can only have the column `weight` and %s; not %s.",
      format_items(quote_items(keys), max = Inf), format_items(quote_items(other), max = Inf)
    ), call = call)
  }
  cols <- intersect(keys, names(table))
  if (length(cols) == 0L) {
    if (nrow(table) != 1L) {
      abort_input(paste(
        "Without stressor, `time` or `by` columns, `deviation_weights` must have a",
        "single row."
      ), call = call)
    }
    weight[multi] <- table$weight
    return(weight)
  }
  for (cl in cols) {
    if (anyNA(table[[cl]])) {
      abort_input(sprintf("Column '%s' of `deviation_weights` has missing values.", cl),
                  call = call)
    }
  }
  table_key <- do.call(paste_key, lapply(cols, function(cl) as.character(table[[cl]])))
  if (anyDuplicated(table_key) > 0L) {
    abort_input(sprintf("`deviation_weights` has more than one row for the same %s.",
                        format_items(cols, max = Inf)), call = call)
  }
  cell_key <- do.call(paste_key, lapply(cols, function(cl) {
    if (identical(cl, spec$time)) cells$time else as.character(cells[[cl]])
  }))
  pos <- match(cell_key, table_key)
  unused <- setdiff(seq_len(nrow(table)), pos[multi])
  if (length(unused) > 0L) {
    abort_input(sprintf(
      paste(
        "%d row(s) of `deviation_weights` match no combination of two or more",
        "stressors acting together in the design (first: %s)."
      ),
      length(unused),
      paste(sprintf("%s = %s", cols, vapply(cols, function(cl) {
        as.character(table[[cl]][[unused[[1L]]]])
      }, character(1))), collapse = ", ")
    ), call = call)
  }
  hit <- multi & !is.na(pos)
  weight[hit] <- table$weight[pos[hit]]
  weight
}

# Mean of each observed combination at each place, in each scenario, on the
# scale on which the null models apply. The weight multiplies the deviation;
# with weight 1 this is the control mean times what `truth` expects, plus the
# deviation times the control mean.
sim_cell_means <- function(cells, control, d) {
  ctrl <- control[cells$place]
  ctrl * cells$expected + (cells$weight * d) * ctrl
}

# Mean of the simulated response: for a proportion whose increase means
# sensitivity, the complement of the mean on which the null models apply.
sim_response_means <- function(cells, control, d, complement) {
  m <- sim_cell_means(cells, control, d)
  if (complement) 1 - m else m
}

sim_truth_table <- function(cells, control, deviation, spec, complement = FALSE) {
  rows <- lapply(deviation, function(d) {
    out <- data.frame(deviation = rep(d, nrow(cells)), stringsAsFactors = FALSE)
    if (length(spec$by) > 0L) {
      out$context <- cells$context
      for (b in spec$by) {
        out[[b]] <- cells[[b]]
      }
    }
    if (!is.null(spec$time)) {
      out$time <- cells$time
    }
    for (s in spec$stressors) {
      out[[s]] <- cells[[s]]
    }
    out$cell <- cells$cell
    out$n_units <- cells$n_units
    out$n_stressed <- cells$n_stressed
    out$control_mean <- control[cells$place]
    out$expected <- cells$expected
    out$weight <- cells$weight
    if (complement) {
      out$complement <- sim_cell_means(cells, control, d)
    }
    out$mean <- sim_response_means(cells, control, d, complement)
    out
  })
  bind_rows_base(rows)
}

sim_check_means <- function(truth_table, family, random_sd, spec, call = sys.call(-1)) {
  mu <- truth_table$mean
  bad <- if (family %in% sim_binomial_families()) {
    mu < 0 | mu > 1
  } else if (family %in% c("gamma", "lognormal")) {
    mu <= 0
  } else if (identical(family, "gaussian")) {
    !is.finite(mu)
  } else {
    mu < 0
  }
  label <- function(rows) {
    context <- if (is.null(truth_table$context)) "" else truth_table$context[rows]
    out <- short_cells(truth_table$cell[rows], spec$control, context)
    if (!is.null(truth_table$time)) {
      out <- paste0(out, " at ", spec$time, " = ", truth_table$time[rows])
    }
    out
  }
  if (any(bad)) {
    rows <- which(bad)
    abort_input(sprintf(
      paste(
        "The %s distribution cannot have the mean that the effects, `truth` and",
        "`deviation` give to %s (%s). Use weaker effects, another deviation or",
        "another `truth`."
      ),
      family,
      format_items(quote_items(unique(label(rows))), max = 3L),
      format_items(sprintf("%s with deviation %s", signif(mu[rows], 3),
                           format(truth_table$deviation[rows])), max = 3L)
    ), call = call)
  }
  if (length(random_sd) > 0L && any(random_sd > 0) && family != "gaussian") {
    edge <- if (family %in% sim_binomial_families()) mu <= 0 | mu >= 1 else mu <= 0
    if (any(edge)) {
      abort_input(paste(
        "Random intercepts are added on the scale of the link function, which needs",
        "means strictly inside the range of the distribution (no mean of 0",
        if (family %in% sim_binomial_families()) "or 1)." else ")."
      ), call = call)
    }
  }
  invisible()
}

# The interactions that estimate_interactions() estimates: one row per
# identifiable set, null model and estimand. Sets without each stressor
# alone at its level are estimated only from curves (BL and CA, net); pure
# interactions need the lower-order combinations and are not defined for
# SAM, CA, BL beyond three stressors, nor DO beyond two.
sim_estimated <- function(design, null_models) {
  sets <- design$sets
  curve_ok <- if (is.null(sets$curve_identifiable)) {
    rep(FALSE, nrow(sets))
  } else {
    sets$curve_identifiable %in% TRUE
  }
  rows <- list()
  for (i in which(sets$net_identifiable | curve_ok)) {
    s <- sets[i, , drop = FALSE]
    curve_only <- !isTRUE(s$net_identifiable)
    models <- if (curve_only) intersect(null_models, c("BL", "CA")) else null_models
    for (nm in models) {
      if (identical(nm, "DO") && s$order > 2L) next
      estimands <- "net"
      if (s$order >= 3L && !curve_only && isTRUE(s$pure_identifiable) &&
          !nm %in% c("SAM", "CA") && !(identical(nm, "BL") && s$order > 3L)) {
        estimands <- c("net", "pure")
      }
      for (est in estimands) {
        rows[[length(rows) + 1L]] <- data.frame(row = i, null_model = nm, estimand = est,
                                                stringsAsFactors = FALSE)
      }
    }
  }
  bind_rows_base(rows, template = data.frame(row = integer(), null_model = character(),
                                             estimand = character(), stringsAsFactors = FALSE))
}

# Sampling times at which a set is estimated, as estimate_interactions() does:
# those of its group, without the baseline times of its stressors (NA without
# sampling times); with `overall`, "overall" when there are two or more.
sim_set_times <- function(design, places, s, overall) {
  times <- places$time[places$context == s$context]
  if (all(is.na(times))) {
    return(NA_character_)
  }
  times <- times[!times %in% set_baseline(baseline_times(design$spec), design, s)]
  if (overall && length(times) >= 2L) c(times, "overall") else times
}

# True interactions under every null model analysed: the formulas of
# estimate_interactions() applied to the true means of the cells of each set
# at each sampling time, and their averages over times.
sim_true_values <- function(design, setup, truth, deviation, null_models, sam_shape, overall) {
  spec <- design$spec
  places <- setup$places
  cells <- setup$cells
  todo <- sim_estimated(design, null_models)
  weight_key <- paste_key(cells$context, cells$time, cells$cell)
  # What truth expects for a combination at a place does not change with the
  # deviation: computed once.
  memo <- new.env(parent = emptyenv())
  expected_at <- function(levels, label, place) {
    key <- paste_key(label, place)
    hit <- memo[[key]]
    if (is.null(hit)) {
      hit <- sim_cell_expected(levels, place, setup$effects, spec, truth, sam_shape)
      assign(key, hit, envir = memo)
    }
    hit
  }
  rows <- list()
  for (d in deviation) {
    for (i in unique(todo$row)) {
      s <- design$sets[i, , drop = FALSE]
      m <- s$order
      in_set <- strsplit(s$stressors, " x ", fixed = TRUE)[[1L]]
      comb <- design$cells[design$cells$context == s$context & design$cells$cell == s$levels,
                           spec$stressors, drop = FALSE]
      if (nrow(comb) == 0L) {
        comb <- design$cells[design$cells$cell == s$levels, spec$stressors, drop = FALSE]
      }
      comb <- stats::setNames(as.character(unlist(comb[1L, ])), spec$stressors)
      sc <- design$set_cells[[s$set_id]]
      sc_context <- set_cell_contexts(sc, s)
      times <- sim_set_times(design, places, s, overall = FALSE)
      here <- todo[todo$row == i, , drop = FALSE]
      per_time <- list()
      for (tt in times) {
        set_place <- match(paste_key(s$context, tt), places$key)
        # Means of every subset of the set, in the order of all_subsets(): the
        # stressors of the set outside the subset at their control, each cell
        # in the group where it was observed.
        M <- matrix(vapply(all_subsets(m), function(t) {
          levels <- comb
          for (j in setdiff(seq_len(m), t)) {
            levels[[in_set[[j]]]] <- spec$control[[in_set[[j]]]]
          }
          label <- make_cell_label(as.list(levels), spec$stressors)
          ctx <- sc_context[match(label, sc$cell)]
          place <- if (is.na(ctx)) NA_integer_ else match(paste_key(ctx, tt), places$key)
          if (is.na(place)) {
            ctx <- s$context
            place <- set_place
          }
          e <- expected_at(levels, label, place)
          k <- match(paste_key(ctx, tt, label), weight_key)
          w <- if (e$n_stressed >= 2L && !is.na(k)) cells$weight[[k]] else 0
          ctrl <- setup$control[[place]]
          ctrl * e$expected + (w * d) * ctrl
        }, numeric(1)), nrow = 1L)
        w <- contrast_weights(m)
        for (k in seq_len(nrow(here))) {
          nm <- here$null_model[[k]]
          sp <- Filter(function(p) {
            identical(p$component, "interaction") && identical(p$estimand, here$estimand[[k]])
          }, component_specs(nm, m, in_set, w))[[1L]]
          value <- sim_true_interaction(nm, sp, m, M, s, comb, setup$effects, spec, sam_shape,
                                        set_place)
          rows[[length(rows) + 1L]] <- data.frame(
            deviation = d, null_model = nm, context = s$context, set_id = s$set_id, time = tt,
            estimand = sp$estimand, true_estimate = value[["estimate"]],
            true_relative = value[["relative"]], all_zero = NA, stringsAsFactors = FALSE
          )
          per_time[[paste_key(nm, sp$estimand)]] <- c(per_time[[paste_key(nm, sp$estimand)]],
                                                      list(value))
        }
      }
      if (overall && length(times) >= 2L) {
        for (k in seq_len(nrow(here))) {
          nm <- here$null_model[[k]]
          est <- here$estimand[[k]]
          values <- per_time[[paste_key(nm, est)]]
          estimates <- vapply(values, `[[`, numeric(1), "estimate")
          relatives <- vapply(values, `[[`, numeric(1), "relative")
          rows[[length(rows) + 1L]] <- data.frame(
            deviation = d, null_model = nm, context = s$context, set_id = s$set_id,
            time = "overall", estimand = est, true_estimate = mean(estimates),
            true_relative = mean(relatives),
            all_zero = if (anyNA(relatives)) NA else all(abs(relatives) < 1e-9),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  bind_rows_base(rows, template = data.frame(
    deviation = numeric(), null_model = character(), context = character(),
    set_id = character(), time = character(), estimand = character(),
    true_estimate = numeric(), true_relative = numeric(), all_zero = logical(),
    stringsAsFactors = FALSE
  ))
}

sim_true_interaction <- function(nm, sp, m, M, s, comb, effects, spec, sam_shape, place) {
  none <- c(estimate = NA_real_, relative = NA_real_)
  if (identical(nm, "CA")) {
    in_set <- strsplit(s$stressors, " x ", fixed = TRUE)[[1L]]
    if (nzchar(s$background) || !all(effects$is_function[in_set])) {
      return(none)
    }
    x <- vapply(in_set, function(v) as.numeric(comb[[v]]) - as.numeric(spec$control[[v]]),
                numeric(1))
    funs <- stats::setNames(lapply(in_set, function(v) effects$funs[[v]][[place]]), in_set)
    expected <- sim_ca_relative(funs, x)
    value <- M[1L, ncol(M)] / M[1L, 1L] - expected
    if (abs(value) < 1e-9) value <- 0
    return(c(estimate = value, relative = value))
  }
  use <- if (identical(nm, "DO")) 1:4 else which(sp$weights != 0)
  # The domain of each null model: MU takes the logarithm of every mean it
  # uses; BL and SAM divide by the reference only, so a combination with mean
  # zero (what SAM predicts for strong effects) has a true interaction.
  if (identical(nm, "MU") && any(M[, use] <= 0)) {
    return(none)
  }
  if (nm %in% c("BL", "SAM") && any(M[, 1L] <= 0)) {
    return(none)
  }
  if (identical(nm, "SAM")) {
    sp$shape <- sam_shape
  }
  fun <- contrast_function(nm, sp, m, use)
  D <- M[, use, drop = FALSE]
  estimate <- unname(fun(D))
  relative <- if (M[1L, 1L] > 0) unname(relative_function(nm, sp, m, use, fun)(D)) else NA_real_
  # Rounding error of a true zero (e.g. 0.6 * 0.8 - 0.48) is zero.
  scale <- if (identical(nm, "AD") || identical(nm, "DO")) max(1, abs(M[1L, 1L])) else 1
  if (is.finite(estimate) && abs(estimate) < 1e-9 * scale) estimate <- 0
  if (is.finite(relative) && abs(relative) < 1e-9) relative <- 0
  c(estimate = estimate, relative = relative)
}

# Simulation ------------------------------------------------------------------------

# Prefix of the response columns, not used by any column of the data (and
# without a leading dot, which marks the internal columns).
sim_response_prefix <- function(columns) {
  prefix <- "sim_"
  k <- 1L
  while (any(startsWith(columns, prefix))) {
    k <- k + 1L
    prefix <- sprintf("sim%d_", k)
  }
  prefix
}

sim_trials_column <- function(columns, prefix) {
  name <- paste0(prefix, "trials")
  k <- 1L
  while (name %in% columns) {
    k <- k + 1L
    name <- sprintf("%strials%d", prefix, k)
  }
  name
}

# Grouping of the observations for each random intercept (the units, or the
# groups of a `groups` column made unique within `by` groups) and, with
# `time_correlation`, what the autoregressive effects of the units need.
sim_random_structure <- function(frame, spec, random_sd, time_correlation) {
  factors <- lapply(stats::setNames(names(random_sd), names(random_sd)), function(g) {
    factor(if (identical(g, spec$unit)) frame$.unit else frame[[group_column(g)]])
  })
  ar <- if (is.null(time_correlation)) {
    NULL
  } else {
    list(rho = time_correlation, unit = spec$unit, time = as.integer(frame$.time),
         n_times = nlevels(frame$.time))
  }
  list(factors = factors, ar = ar)
}

# Responses of one batch of `n` experiments (observations x experiments),
# with random intercepts on the scale of the link: one draw per level of each
# factor of `re_factors` and experiment, or, for the units with `ar`, one per
# unit and sampling time, autoregressive over the times.
sim_responses <- function(mu, family, parameters, random_sd, re_factors, n, ar = NULL) {
  link <- sim_link(family)
  eta <- matrix(link$fun(mu), nrow = length(mu), ncol = n)
  for (g in names(random_sd)) {
    sd <- random_sd[[g]]
    if (sd <= 0) next
    labels <- re_factors[[g]]
    if (!is.null(ar) && identical(g, ar$unit)) {
      eta <- eta + sim_ar1_effects(as.integer(labels), nlevels(labels), ar$time, ar$n_times,
                                   sd, ar$rho, n)
      next
    }
    b <- matrix(stats::rnorm(nlevels(labels) * n, 0, sd), nrow = nlevels(labels))
    eta <- eta + b[as.integer(labels), , drop = FALSE]
  }
  means <- link$inv(eta)
  sim_draw(means, family, parameters, trials = parameters$trials_values)
}

# Random effects of the units, stationary first-order autoregressive over the
# sampling times (by their order), with standard deviation `sd` at each time:
# one column per experiment, one row per observation.
sim_ar1_effects <- function(unit, n_units, time, n_times, sd, rho, n) {
  out <- matrix(0, length(unit), n)
  b <- matrix(stats::rnorm(n_units * n, 0, sd), nrow = n_units)
  for (k in seq_len(n_times)) {
    if (k > 1L) {
      b <- rho * b + sqrt(1 - rho^2) * matrix(stats::rnorm(n_units * n, 0, sd), nrow = n_units)
    }
    rows <- which(time == k)
    if (length(rows) > 0L) {
      out[rows, ] <- b[unit[rows], , drop = FALSE]
    }
  }
  out
}

# Batches of up to 20 experiments of every scenario, in order: for each one,
# the seeds of its fit and its estimates and its responses.
sim_draw_jobs <- function(deviation, setup, frame, family, parameters, random_sd, random,
                          n_experiments) {
  batch <- 20L
  starts <- seq(1L, n_experiments, by = batch)
  cells <- setup$cells
  index <- match(paste_key(frame$.context, as.character(frame$.time), frame$.cell),
                 paste_key(cells$context, cells$time, cells$cell))
  jobs <- list()
  for (k in seq_along(deviation)) {
    d <- deviation[[k]]
    mu <- sim_response_means(cells, setup$control, d, setup$complement)[index]
    for (b in starts) {
      ids <- b:min(b + batch - 1L, n_experiments)
      fit_seed <- sample.int(.Machine$integer.max, 1L)
      estimate_seed <- sample.int(.Machine$integer.max, 1L)
      Y <- sim_responses(mu, family, parameters, random_sd, random$factors, length(ids),
                         random$ar)
      jobs[[length(jobs) + 1L]] <- list(scenario = k, deviation = d, ids = ids,
                                        fit_seed = fit_seed, estimate_seed = estimate_seed,
                                        Y = Y)
    }
  }
  jobs
}

# One batch: fit_responses() and estimate_interactions() on its responses
# (fit_surfaces() and estimate_surfaces() for simulate_surfaces()).
sim_analyse_job <- function(job, shared) {
  if (identical(shared$analysis, "surface")) {
    return(sim_analyse_surface_job(job, shared))
  }
  started <- proc.time()[["elapsed"]]
  ids <- job$ids
  responses <- paste0(shared$prefix, formatC(ids, width = shared$digits, flag = "0"))
  Y <- job$Y
  colnames(Y) <- responses
  sim_data <- cbind(shared$data, as.data.frame(Y, stringsAsFactors = FALSE))
  trials <- if (is.null(shared$trials_col)) {
    NULL
  } else {
    stats::setNames(rep(shared$trials_col, length(responses)), responses)
  }
  fit <- do.call(fit_responses, c(list(
    data = sim_data, responses = responses, design = shared$design,
    families = shared$families, trials = trials, residual_checks = shared$residual_checks,
    seed = job$fit_seed, quiet = TRUE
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
  est <- do.call(estimate_interactions, c(list(
    fit = fit, null_models = shared$null_models, margin = shared$margin,
    sensitivity = if (isTRUE(shared$sensitivity)) responses else NULL,
    seed = job$estimate_seed
  ), shared$estimate_args))
  rows <- est$estimates[est$estimates$component == "interaction", , drop = FALSE]
  rm(fit, est)
  experiments <- if (nrow(rows) > 0L) {
    sim_experiment_rows(rows, job$deviation, ids, responses, family_of,
                        shared$design$spec$by, shared$alpha, !is.null(shared$margin))
  } else {
    NULL
  }
  list(scenario = job$scenario, experiments = experiments, failed = failed,
       selected = unname(family_of[ok]), elapsed = proc.time()[["elapsed"]] - started)
}

# Analyses the batches in order, in this session or in `cores` R processes.
sim_analyse_jobs <- function(jobs, shared, cores, deviation, n_experiments, quiet) {
  out <- vector("list", length(jobs))
  started <- proc.time()[["elapsed"]]
  total <- n_experiments * length(deviation)
  done <- 0L
  report <- function(text_done) {
    spent <- proc.time()[["elapsed"]] - started
    left <- spent / done * (total - done)
    message(sprintf("%s%s", text_done,
                    if (done < total) sprintf(" (about %s left)", format_duration(left)) else ""))
  }
  if (cores == 1L || length(jobs) == 1L) {
    for (j in seq_along(jobs)) {
      out[[j]] <- sim_analyse_job(jobs[[j]], shared)
      done <- done + length(jobs[[j]]$ids)
      if (!quiet) {
        report(sprintf("Deviation %s: %d of %d experiments",
                       format_number(jobs[[j]]$deviation), max(jobs[[j]]$ids), n_experiments))
      }
    }
    return(out)
  }
  cl <- parallel::makeCluster(min(cores, length(jobs)))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  # The libraries of this session, then must. (.libPaths itself cannot be
  # sent: it would set the paths of its own copy.)
  loaded <- tryCatch({
    parallel::clusterCall(cl, eval, substitute(.libPaths(paths), list(paths = .libPaths())),
                          envir = baseenv())
    parallel::clusterCall(cl, base::loadNamespace, "must")
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(loaded)) {
    abort_input(sprintf(
      paste(
        "The R processes started for `cores` could not load must (%s). Install it",
        "(they cannot use a version loaded with pkgload) or use `cores = 1`."
      ), loaded
    ))
  }
  if (!quiet) {
    message(sprintf("Analysing on %d R processes.", length(cl)))
  }
  parallel::clusterCall(cl, sim_worker_setup, shared)
  # Batches go to the process that is free (load balancing), four per process
  # between progress messages.
  chunks <- split(seq_along(jobs), ceiling(seq_along(jobs) / (4L * length(cl))))
  for (chunk in chunks) {
    out[chunk] <- parallel::clusterApplyLB(cl, jobs[chunk], sim_worker_job)
    done <- done + sum(vapply(jobs[chunk], function(j) length(j$ids), integer(1)))
    if (!quiet) {
      report(sprintf("%d of %d experiments", done, total))
    }
  }
  out
}

# What the R processes of `cores` keep between batches.
sim_worker <- new.env(parent = emptyenv())

sim_worker_setup <- function(shared) {
  assign("shared", shared, envir = sim_worker)
  invisible(TRUE)
}

sim_worker_job <- function(job) {
  sim_analyse_job(job, get("shared", envir = sim_worker))
}

# glmmTMB before 1.1.12 runs gc() before each fit (system.time() in fitTMB()).
sim_message_glmmtmb <- function() {
  version <- tryCatch(utils::packageVersion("glmmTMB"), error = function(e) NULL)
  if (!is.null(version) && version < "1.1.12") {
    message(sprintf(paste(
      "glmmTMB %s runs a full garbage collection before each model fit, which makes",
      "the simulation several times slower; glmmTMB 1.1.12 or later does not."
    ), version))
  }
  invisible()
}

sim_family_table <- function(selected, deviation) {
  if (length(selected) == 0L) {
    return(NULL)
  }
  rows <- lapply(seq_along(deviation), function(k) {
    here <- selected[names(selected) == as.character(k)]
    if (length(here) == 0L) {
      return(NULL)
    }
    tab <- table(unname(here))
    data.frame(deviation = deviation[[k]], family = names(tab), n = as.integer(tab),
               stringsAsFactors = FALSE)
  })
  bind_rows_base(rows)
}

sim_experiment_rows <- function(rows, d, ids, responses, family_of, by, alpha, has_margin) {
  tested <- rows$status %in% c("ok", "boundary") & is.finite(rows$p_adjusted)
  out <- data.frame(deviation = rep(d, nrow(rows)),
                    experiment = ids[match(rows$response, responses)],
                    stringsAsFactors = FALSE)
  for (col in c("null_model", "context", by, "time", "set_id", "order", "stressors", "levels",
                "background", "estimand", "estimate", "lower", "upper", "relative",
                "relative_lower", "relative_upper", "resolution", "p_value", "p_adjusted",
                "p_equivalence_adjusted", "status")) {
    out[[col]] <- if (is.null(rows[[col]])) rep(NA_real_, nrow(rows)) else rows[[col]]
  }
  out$time <- as.character(out$time)
  out$family <- unname(family_of[rows$response])
  out$detected <- ifelse(tested, rows$p_adjusted < alpha, NA)
  out$verdict <- interaction_verdict(rows$p_adjusted, rows$p_equivalence_adjusted, rows$status,
                                     alpha, has_margin)
  out
}

sim_empty_experiments <- function(by) {
  out <- data.frame(deviation = numeric(), experiment = integer(), null_model = character(),
                    context = character(), stringsAsFactors = FALSE)
  for (b in by) {
    out[[b]] <- character()
  }
  cbind(out, data.frame(
    time = character(), set_id = character(), order = integer(), stressors = character(),
    levels = character(), background = character(), estimand = character(),
    estimate = numeric(), lower = numeric(), upper = numeric(), relative = numeric(),
    relative_lower = numeric(), relative_upper = numeric(), resolution = numeric(),
    p_value = numeric(), p_adjusted = numeric(), p_equivalence_adjusted = numeric(),
    status = character(), family = character(), detected = logical(), verdict = character(),
    stringsAsFactors = FALSE
  ))
}

# A number as text without padding or trailing zeros: 0, -0.25.
format_number <- function(x) {
  as.character(signif(x, 6))
}

format_duration <- function(seconds) {
  if (!is.finite(seconds)) {
    return("?")
  }
  if (seconds < 90) {
    sprintf("%.0f s", seconds)
  } else if (seconds < 5400) {
    sprintf("%.0f min", seconds / 60)
  } else {
    sprintf("%.1f h", seconds / 3600)
  }
}

# Summary -------------------------------------------------------------------------

sim_summarise <- function(experiments, true_values, design, places, deviation, null_models,
                          truth, n_experiments, has_margin, overall, resampling) {
  spec <- design$spec
  todo <- sim_estimated(design, null_models)
  e_key <- paste_key(experiments$deviation, experiments$null_model, experiments$set_id,
                     experiments$time, experiments$estimand)
  e_split <- split(seq_len(nrow(experiments)), e_key)
  tv_key <- paste_key(true_values$deviation, true_values$null_model, true_values$set_id,
                      true_values$time, true_values$estimand)
  rows <- list()
  for (d in deviation) {
    for (nm in null_models) {
      here <- todo[todo$null_model == nm, , drop = FALSE]
      for (i in unique(here$row)) {
        s <- design$sets[i, , drop = FALSE]
        estimands <- here$estimand[here$row == i]
        estimands <- estimands[order(match(estimands, c("net", "pure")))]
        for (tt in sim_set_times(design, places, s, overall)) {
          for (est in estimands) {
            key <- paste_key(d, nm, s$set_id, tt, est)
            e <- experiments[if (is.null(e_split[[key]])) integer() else e_split[[key]], ,
                             drop = FALSE]
            tv <- true_values[tv_key == key, , drop = FALSE]
            rows[[length(rows) + 1L]] <- sim_rates(e, tv, s, spec, d, nm, truth, est, tt,
                                                   n_experiments, has_margin, resampling)
          }
        }
      }
    }
  }
  bind_rows_base(rows)
}

sim_rates <- function(e, tv, s, spec, d, nm, truth, est, tt, n_experiments, has_margin,
                      resampling) {
  tested <- e[!is.na(e$detected), , drop = FALSE]
  n <- nrow(tested)
  share <- function(x) if (n == 0L) NA_real_ else sum(x %in% TRUE) / n
  detected <- share(tested$detected)
  true_estimate <- if (nrow(tv) > 0L) tv$true_estimate[[1L]] else NA_real_
  true_relative <- if (nrow(tv) > 0L) tv$true_relative[[1L]] else NA_real_
  # Over all times, the resampling test is of no interaction at any time.
  null_true <- if (identical(tt, "overall") && resampling && nrow(tv) > 0L) {
    tv$all_zero[[1L]]
  } else if (is.na(true_relative)) {
    NA
  } else {
    abs(true_relative) < 1e-9
  }
  quantity <- if (is.na(null_true)) {
    NA_character_
  } else if (null_true) {
    "type I error"
  } else {
    "power"
  }
  finite <- is.finite(tested$estimate)
  covered <- is.finite(tested$lower) & is.finite(tested$upper)
  out <- data.frame(deviation = d, truth = truth, null_model = nm, context = s$context,
                    stringsAsFactors = FALSE)
  for (b in spec$by) {
    out[[b]] <- s[[b]]
  }
  out$time <- tt
  out <- cbind(out, data.frame(
    set_id = s$set_id, order = s$order, stressors = s$stressors, levels = s$levels,
    background = s$background, estimand = est, true_estimate = true_estimate,
    true_relative = true_relative, quantity = quantity, n_experiments = n_experiments,
    n_estimated = n, detected = detected,
    detected_mc_se = if (n == 0L) NA_real_ else sqrt(detected * (1 - detected) / n),
    detected_positive = share(tested$detected & tested$estimate > 0),
    detected_negative = share(tested$detected & tested$estimate < 0),
    mean_estimate = if (any(finite)) mean(tested$estimate[finite]) else NA_real_,
    stringsAsFactors = FALSE
  ))
  out$bias <- out$mean_estimate - true_estimate
  out$coverage <- if (any(covered) && is.finite(true_estimate)) {
    mean(tested$lower[covered] <= true_estimate & true_estimate <= tested$upper[covered])
  } else {
    NA_real_
  }
  magnitude <- sim_magnitude(tested, true_estimate, null_true)
  out$resolution <- magnitude$resolution
  out$exaggeration <- magnitude$exaggeration
  out$wrong_sign <- magnitude$wrong_sign
  if (has_margin) {
    v <- tested$verdict
    out$equivalent <- share(v %in% "equivalent")
    out$negligible <- share(v %in% "negligible")
    out$deviation_verdict <- share(v %in% "deviation")
    out$inconclusive <- share(v %in% "inconclusive")
  }
  out
}

# Resolution of the experiments (median half-width of the intervals of the
# relative deviation) and, when the true interaction is not zero, the errors
# of the interactions detected: the exaggeration ratio, the mean of
# |estimate| / |true| among them (the expected type M error of Gelman and
# Carlin 2014), and the share with the sign opposite to the true one (type S).
# Detections without an estimate (combinations with only zeros) are left out.
sim_magnitude <- function(tested, true_estimate, null_true) {
  res <- tested$resolution[is.finite(tested$resolution)]
  out <- list(resolution = if (length(res) > 0L) stats::median(res) else NA_real_,
              exaggeration = NA_real_, wrong_sign = NA_real_)
  if (!isFALSE(null_true) || !is.finite(true_estimate) || true_estimate == 0) {
    return(out)
  }
  detected <- tested$detected %in% TRUE & is.finite(tested$estimate)
  if (any(detected)) {
    est <- tested$estimate[detected]
    out$exaggeration <- mean(abs(est) / abs(true_estimate))
    out$wrong_sign <- mean(sign(est) != sign(true_estimate))
  }
  out
}

# Methods ---------------------------------------------------------------------------

#' @export
print.must_simulation <- function(x, n = 12L, ...) {
  s <- x$settings
  design <- x$design
  spec <- design$spec
  cells <- design$cells
  cat(sprintf("<must_simulation> %d experiments per scenario (seed %s)\n", s$n_experiments,
              s$seed))
  times <- if (is.null(spec$time)) character() else unique(x$truth$time)
  cat(sprintf("Design: %d treatment combinations, %d units%s%s\n", nrow(cells),
              sum(cells$n_units),
              if (length(times) > 0L) sprintf(", %d sampling times", length(times)) else "",
              if (length(spec$by) > 0L) {
                sprintf(" in %d groups", length(unique(cells$context)))
              } else {
                ""
              }))
  params <- s$parameters
  control <- range(x$truth$control_mean)
  cat(sprintf("Simulated: %s%s, control mean %s; stressors alone combine as %s\n", s$family,
              if (length(params) > 0L) {
                paste0(" (", paste(names(params), vapply(params, function(p) {
                  if (is.numeric(p)) format_number(p) else as.character(p)
                }, character(1)), sep = " = ", collapse = ", "), ")")
              } else {
                ""
              },
              if (control[[1L]] == control[[2L]]) {
                format_number(control[[1L]])
              } else {
                sprintf("%s to %s", format_number(control[[1L]]), format_number(control[[2L]]))
              },
              s$truth))
  if (isTRUE(s$sensitivity)) {
    cat(if (s$family %in% sim_binomial_families()) {
      paste("An increase in the response means sensitivity: the null models, the control",
            "mean and the effects are those of its complement (1 - p)\n")
    } else {
      "An increase in the response means sensitivity: additive null model only\n"
    })
  }
  cat(sprintf("Deviation of the combinations (share of the control mean): %s%s\n",
              paste(format_number(s$deviation), collapse = ", "),
              if (is.null(s$deviation_weights)) "" else ", times their weights"))
  if (!is.null(s$time_correlation)) {
    cat(sprintf("Random effects of the units correlated %s between consecutive times\n",
                format_number(s$time_correlation)))
  }
  cat(sprintf(
    "Analysis: %s; null models %s; detected when the adjusted p < %s%s\n",
    if (is.null(s$families)) {
      "distribution chosen by fit_responses()"
    } else {
      paste(s$families, collapse = ", ")
    },
    paste(s$null_models, collapse = ", "), format_number(s$alpha),
    if (is.null(s$margin)) "" else sprintf("; margin %s", format_number(s$margin))
  ))
  failed <- nrow(x$diagnostics$failed)
  if (failed > 0L) {
    cat(sprintf("Models that failed: %d of %d experiments (see $diagnostics$failed)\n",
                failed, s$n_experiments * length(s$deviation)))
  }
  res <- x$results
  if (nrow(res) == 0L) {
    cat("No interaction could be estimated.\n")
    return(invisible(x))
  }
  show <- data.frame(deviation = format_number(res$deviation), null_model = res$null_model,
                     set = res$set_id, stringsAsFactors = FALSE)
  if (length(spec$by) > 0L) {
    show$context <- res$context
  }
  if (!all(is.na(res$time))) {
    show$time <- res$time
  }
  if (any(res$estimand == "pure")) {
    show$estimand <- res$estimand
  }
  show$true <- ifelse(is.na(res$true_relative), "?", format_number(signif(res$true_relative, 3)))
  show$rate <- ifelse(is.na(res$quantity), "detected", res$quantity)
  show$detected <- ifelse(is.na(res$detected), "-", sprintf("%.3f", res$detected))
  show$mc_se <- ifelse(is.na(res$detected_mc_se), "-", sprintf("%.3f", res$detected_mc_se))
  show$n <- res$n_estimated
  if (!is.null(res$resolution)) {
    show$resolution <- ifelse(is.na(res$resolution), "-", format(signif(res$resolution, 2)))
    show$exaggeration <- ifelse(is.na(res$exaggeration), "-",
                                sprintf("%.1f", res$exaggeration))
    show$wrong_sign <- ifelse(is.na(res$wrong_sign), "-", sprintf("%.3f", res$wrong_sign))
  }
  if (!is.null(s$margin)) {
    show$equivalent <- ifelse(is.na(res$equivalent), "-", sprintf("%.3f", res$equivalent))
  }
  cat("\n")
  print(utils::head(show, n), row.names = FALSE)
  if (nrow(show) > n) {
    cat(sprintf("... %d more rows in $results\n", nrow(show) - n))
  }
  sets <- unique(res[, c("set_id", "levels")])
  if (nrow(sets) <= 8L) {
    cat("\nSets: ", paste(sprintf("%s = %s", sets$set_id,
                                    compact_levels(sets$levels, spec$control)),
                            collapse = "; "), "\n", sep = "")
  }
  cat(paste("true: the relative deviation that the true means give under each null model;",
            "resolution: median half-width of the intervals of the relative deviation;",
            "exaggeration and wrong_sign: of the detected interactions.\n"))
  invisible(x)
}

#' Plot the rates of a simulated design
#'
#' Draws, for one contrast set (and sampling time), the share of the
#' simulated experiments in which [simulate_design()] detected an
#' interaction, against the simulated deviation, for each null model
#' analysed: a power curve, whose value at the true null model's zero
#' deviation is its type I error.
#'
#' @param x A `must_simulation` object from [simulate_design()].
#' @param set_id Contrast set to draw (as in `x$results$set_id`). Default:
#'   the first one.
#' @param context For designs with `by` groups, the group of the set (as in
#'   `x$results$context`). Default: the first one.
#' @param time For designs with sampling times, the time to draw (as in
#'   `x$results$time`). Default: `"overall"`, the average over times, when
#'   the set has it, otherwise its first time.
#' @param estimand `"net"` (default) or `"pure"`.
#' @param null_model Null models to draw. Default: all those analysed.
#' @param main Title. Default: the levels of the set.
#' @param palette Colours: `NULL` (default) for the option `must.palette`
#'   (`"must"`, the palette of the package, unless set otherwise), the name
#'   of a palette of [grDevices::hcl.colors()] such as `"viridis"`, a vector
#'   of colours or a function of the number of colours (see
#'   [must_palette()]).
#' @param ... Not used.
#'
#' @return Invisibly, the rows of `x$results` that were drawn.
#'
#' @details Filled points are powers (the true interaction is not zero),
#'   open points type I errors; bars span two Monte Carlo standard errors on
#'   each side, and the dashed line marks `alpha`.
#'
#' @seealso [autoplot.must_simulation()] for the same plot with ggplot2, in
#'   panels.
#' @examples
#' jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
#'                     replicate = 1:4, stringsAsFactors = FALSE)
#' design <- describe_design(jars, c("salinity", "warming"),
#'   control = c(salinity = "ambient", warming = "no"))
#' sim <- simulate_design(jars, design, control_mean = 10,
#'   effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
#'   family = "gaussian", parameters = list(sd = 1), deviation = c(-0.3, 0),
#'   families = list(gaussian = stats::gaussian()), n_experiments = 4,
#'   seed = 1, quiet = TRUE)
#' plot(sim)
#' @export
plot.must_simulation <- function(x, set_id = NULL, context = NULL, time = NULL,
                                 estimand = "net", null_model = NULL, main = NULL,
                                 palette = NULL, ...) {
  palette <- resolve_palette(palette, call = sys.call())
  res <- x$results
  if (nrow(res) == 0L) {
    abort_input("There are no rates to plot: no interaction could be estimated.")
  }
  check_choice(estimand, c("net", "pure"))
  if (is.null(context)) {
    context <- res$context[[1L]]
  }
  check_choice(context, unique(res$context))
  res <- res[res$context == context, , drop = FALSE]
  if (is.null(set_id)) {
    set_id <- res$set_id[[1L]]
  }
  check_choice(set_id, unique(res$set_id))
  res <- res[res$set_id == set_id & res$estimand == estimand, , drop = FALSE]
  if (nrow(res) == 0L) {
    abort_input(sprintf("Set %s has no %s interaction.", set_id, estimand))
  }
  if (!all(is.na(res$time))) {
    if (is.null(time)) {
      time <- if ("overall" %in% res$time) "overall" else res$time[[1L]]
    }
    check_choice(as.character(time), unique(res$time), arg = "time")
    res <- res[res$time %in% as.character(time), , drop = FALSE]
  } else {
    time <- NULL
  }
  models <- unique(res$null_model)
  if (!is.null(null_model)) {
    if (!is.character(null_model) || !all(null_model %in% models)) {
      abort_input(sprintf("`null_model` must be among %s.",
                          format_items(quote_items(models), max = Inf)))
    }
    models <- null_model
  }
  res <- res[res$null_model %in% models, , drop = FALSE]
  pal <- plot_palette(palette)
  dev <- sort(unique(res$deviation))
  xlim <- if (length(dev) > 1L) grDevices::extendrange(dev, f = 0.06) else dev + c(-0.1, 0.1)
  offsets <- if (length(models) > 1L) {
    (seq_along(models) - (length(models) + 1) / 2) * 0.012 * diff(xlim)
  } else {
    0
  }
  old <- graphics::par(mar = c(4.2, 4.2, 4.4, 1))
  on.exit(graphics::par(old), add = TRUE)
  if (is.null(main)) {
    main <- paste0(compact_levels(res$levels[[1L]], x$design$spec$control),
                   if (nzchar(context)) paste0(" (", context, ")") else "",
                   if (!is.null(time)) {
                     if (identical(as.character(time), "overall")) {
                       ", average over times"
                     } else {
                       paste0(", ", x$design$spec$time, " ", time)
                     }
                   } else {
                     ""
                   },
                   if (identical(estimand, "pure")) ", pure interaction" else "")
  }
  graphics::plot(NA, xlim = xlim, ylim = c(0, 1),
                 xlab = "Simulated deviation (share of the control mean)",
                 ylab = "Share of experiments with a detected interaction", las = 1,
                 col.axis = pal$ink, col.lab = pal$ink)
  graphics::title(main = main, line = 2.6, col.main = pal$ink)
  graphics::abline(h = x$settings$alpha, lty = 2, col = pal$reference)
  graphics::abline(v = 0, col = pal$faint, lwd = 0.8)
  for (j in seq_along(models)) {
    r <- res[res$null_model == models[[j]], , drop = FALSE]
    r <- r[order(r$deviation), , drop = FALSE]
    col <- pal$models[[models[[j]]]]
    at <- r$deviation + offsets[[j]]
    graphics::lines(at, r$detected, col = col, lwd = 1.5)
    lo <- pmax(0, r$detected - 2 * r$detected_mc_se)
    hi <- pmin(1, r$detected + 2 * r$detected_mc_se)
    ok <- is.finite(lo) & is.finite(hi) & hi > lo
    if (any(ok)) {
      graphics::segments(at[ok], lo[ok], at[ok], hi[ok], col = col, lwd = 1.2)
    }
    filled <- r$quantity %in% "power"
    graphics::points(at, r$detected, pch = pal$model_pch[[models[[j]]]], col = col,
                     bg = ifelse(filled, col, "white"), cex = 1.1)
  }
  graphics::legend("bottom", legend = models, col = pal$models[models],
                   pt.bg = pal$models[models], pch = pal$model_pch[models], lwd = 1.5,
                   horiz = TRUE, bty = "n", inset = c(0, 1.01), xpd = TRUE,
                   text.col = pal$ink)
  invisible(res)
}
