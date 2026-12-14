#' Fit response surfaces over two stressor gradients
#'
#' Fits, for every response, a generalised additive model (GAM) with a smooth
#' surface over the levels of two numeric stressors, for designs in which the
#' stressors are applied along gradients (many levels, few or no replicates
#' per combination) rather than as a few levels in a factorial. The surface
#' is the sum of a smooth of each stressor and a smooth of their interaction
#' (`s(x1) + s(x2) + ti(x1, x2)` in mgcv), one per `by` group and sampling
#' time, and [estimate_surfaces()] then estimates the interaction under each
#' null model at every point of the surface.
#'
#' @param data A data frame with one row per observation and the columns of
#'   the design and the responses.
#' @param responses Names of the response columns (numeric).
#' @param design The output of [describe_design()] for `data`, with two
#'   stressors whose levels are numbers (doses, temperatures). The net
#'   deviations of [estimate_surfaces()] also need the control and
#'   observations along each stressor with the other at its control; its
#'   local interactions need neither (a Latin hypercube without control units
#'   will do). The
#'   `unit`, `groups`, `by`, `time` and a `baseline` common to both
#'   stressors are used; rows shared among `by` groups (`shared`) are not.
#' @param families `NULL` (default) to choose the candidate distributions
#'   from each response (see Details), or a named list of family objects
#'   (from stats or mgcv, such as [stats::Gamma()] or [mgcv::nb()]) to fit
#'   to every response; the one with the lowest AIC is kept.
#' @param trials Named character vector giving, for binomial responses, the
#'   column with the number of trials (the response is then the number of
#'   successes), e.g. `c(survivors = "n_start")`.
#' @param interaction How the smooth of the interaction is penalized (a
#'   scientific choice: see "Interaction smooth"): `"smooth"` (default)
#'   towards its smoothest form, a product of linear trends of the two
#'   stressors, which finds interactions more often but can mark regions
#'   somewhat larger than the true ones; or `"shrink"` towards no
#'   interaction on the scale of the link, which keeps the detected regions
#'   within the true ones but misses more interactions, and suits only the
#'   null model of that scale (the multiplicative model with a log link,
#'   simple addition with an identity link).
#' @param k `NULL` (default) or a named list with the starting basis
#'   dimensions of the smooths: `s` for the smooth of each stressor (default
#'   10) and `ti` for each margin of the interaction smooth (default 5), both
#'   reduced to the number of levels of the stressor when it has fewer (see
#'   "Basis dimensions").
#' @param adapt_k If `TRUE` (default), a smooth whose basis seems too small
#'   is given a larger one and the model refitted (see "Basis dimensions").
#' @param residual_checks If `TRUE` (default), simulation-based residual
#'   checks with the DHARMa package (uniformity, dispersion and zero
#'   inflation) decide which candidate distributions may be selected, as in
#'   [fit_responses()]. Needs DHARMa 0.5.1 or later.
#' @param n_sim_residuals Number of simulated data sets for the residual
#'   checks. Default 500.
#' @param seed `NULL` (default) or a whole number. The residual checks and
#'   the check of the basis dimensions simulate; they run with this seed
#'   through [withr::with_seed()], which restores the random number state of
#'   the session afterwards. With `NULL`, a seed is drawn from the session's
#'   random number stream; either way it is stored in `settings$seed`.
#' @param quiet If `FALSE` (default), a message reports the progress.
#'
#' @return An object of class `must_surface_fit`, a list with `fits` (one
#'   element per response with the selected `model` (an mgcv `gam`), its
#'   `family` and `link`, `status` (`"ok"` or `"failed"`) and `reason`;
#'   `selection`, one row per candidate distribution with `family`, `link`,
#'   `converged`, `aic`, `p_uniformity`, `p_dispersion`, `p_zero_inflation`,
#'   `n_tests_passed`, `residuals_ok`, `selected` and `message`;
#'   `checks_passed` (`TRUE`, `FALSE` if no candidate passed all the residual
#'   checks, or `NA` if they were not run or are not available for the
#'   selected model) and `residual_checks` (the p-values of the selected
#'   model); the `formula`, `n_obs`, `scale` (the dispersion) and `trials`;
#'   `k` (the basis dimensions used), `k_raised` (the bases that were
#'   enlarged) and `k_check` (the check of the basis dimensions of the final
#'   model, from [mgcv::k.check()])), `design`, `data` and `settings` (the
#'   arguments, the seed and the versions of must, R, mgcv and, with the
#'   residual checks, DHARMa).
#'
#' @details
#' **Model.** Each response is modelled as a smooth of each stressor plus a
#' smooth of their interaction, `s(x1) + s(x2) + ti(x1, x2)` (Wood 2017),
#' whose smoothing parameters are estimated by REML: with
#' little evidence of curvature or of an interaction they shrink to straight
#' lines or a plane. With sampling times, each time after the baseline has
#' its own surface (smooths by an ordered factor), the baseline times only
#' their mean, and the random intercepts of the units link the times; with
#' `by` groups, each group has its own surfaces. Random intercepts are added
#' for the units when a unit has several observations (subsamples or
#' repeated samplings) and for the `groups` that [describe_design()] marks
#' as random.
#'
#' **Interaction smooth.** The smoothing penalty of `ti(x1, x2)` pulls the
#' interaction towards a simple shape when the data give little evidence
#' against it. With `interaction = "smooth"` (the default; cubic regression
#' splines, mgcv's `"cr"` basis) that shape is a product of linear trends of
#' the two stressors, which the penalty leaves free; with `"shrink"` (cubic
#' regression splines with shrinkage, `"cs"`) it is no interaction at all.
#' The default prefers marking a region where an interaction may not exist
#' to missing one that does: it detects interactions more often, but when
#' the fit keeps only the product of linear trends its simultaneous bands
#' are too narrow (intervals of penalized smooths cover the truth poorly
#' when it is close to a plane; Marra and Wood 2012), and a detected region
#' can extend beyond the true one, towards the controls, where the true
#' interaction is small or zero. Read the edges of a detected region as
#' uncertain; when its exact extent matters, compare with `"shrink"`, whose
#' weak interactions shrink to zero and whose detected regions stay within
#' the true ones. In simulations of a 5 x 5 design with two replicates
#' (gamma responses with a coefficient of variation of 20%, 100 experiments
#' per scenario), both kept the type I error of the global test at or below
#' 5%; `"smooth"` detected an interaction of 15% of the control in 79% of
#' the experiments and `"shrink"` in 47%, but `"smooth"` marked points where
#' the true interaction was zero in 12% of the experiments with a weak
#' interaction confined to high doses, against none with `"shrink"`, and its
#' simultaneous bands contained the whole true surface in 72% to 96% of the
#' experiments (88% to 99% with `"shrink"`). Both penalties act on the
#' scale of the link, and no interaction on that scale is the null model of
#' the scale: the multiplicative model for a log link, simple addition for
#' an identity link, neither for a logit link. Under any other null model,
#' `"shrink"` pulls a weak or null interaction towards the deviation that
#' the null model of the scale implies: in the same design with a log link
#' and data with no interaction under simple addition, `"shrink"` found one
#' in 25% of the experiments when the effects were weak (each stressor alone
#' reducing the response by up to a third), against 4% with `"smooth"`
#' (with stronger effects, which the penalty cannot pull to zero, 7% and
#' 6%), and [estimate_surfaces()] warns when a null model does not match the
#' scale.
#' The local interactions of [estimate_surfaces()] are affected the most:
#' in a Latin hypercube of 40 units, `"shrink"` found an average local
#' interaction in 32% of the experiments without one under simple addition
#' (6% with `"smooth"`), and under the multiplicative model, with
#' combinations up to 15% of the control below its expectation, it found it
#' in 16% (50% with `"smooth"`). Use [simulate_surfaces()] to compare them
#' for a planned design.
#'
#' **Default candidates.** Responses with `trials` are binomial (logit link);
#' when the Pearson dispersion of the binomial fit exceeds 1, the quasi-
#' binomial fit, which estimates it, is kept (mgcv has no beta-binomial).
#' Whole non-negative numbers are counts: Poisson and negative binomial with
#' the dispersion estimated ([mgcv::nb()]), both with log link, the Poisson
#' kept only if the negative binomial fails, as in [fit_responses()].
#' Continuous values: Gaussian and Gamma with log link if all values are
#' positive; Gaussian and Tweedie ([mgcv::tw()]) if there are zeros;
#' Gaussian otherwise.
#'
#' **Selection.** Candidates whose fit fails or does not converge are
#' discarded. With `residual_checks = TRUE`, responses are simulated from
#' each fitted candidate (`n_sim_residuals` times, conditional on its random
#' effects) and passed to DHARMa (`createDHARMa()`) for its tests of
#' uniformity, dispersion and zero inflation; as in [fit_responses()], a
#' candidate passes when the three give p >= 0.05, only those that pass
#' compete if any does, and otherwise those passing the most tests
#' (`checks_passed = FALSE`: inspect that model before using it). The
#' candidate with the lowest AIC is selected. Quasi-binomial models have no
#' likelihood to simulate from, so they cannot be checked.
#'
#' **Basis dimensions.** `k` sets the largest flexibility of each smooth;
#' REML decides how much of it is used. A spline cannot have more basis
#' functions than distinct values, so each `k` is reduced to the number of
#' levels of its stressor (in every surface). With `adapt_k = TRUE`, after
#' the selection the bases are checked with [mgcv::k.check()]: a smooth of
#' the stressors whose k-index is below 1 with p < 0.05 and whose effective
#' degrees of freedom exceed 80% of the most its basis allows (a pattern left
#' in the residuals by a smooth that uses almost all its flexibility: mgcv's
#' guidance, [mgcv::choose.k], notes that the check matters as the effective
#' degrees of freedom approach that maximum, and that the remedy is to
#' increase `k` and refit) gets its basis doubled, up to the number of
#' levels, and the model is refitted, up to three times.
#' `k_raised` lists what changed. A smooth flagged with fewer degrees of
#' freedom, or already at the number of levels, keeps its basis, and
#' `print()` says so.
#'
#' @references
#' Marra, G., & Wood, S. N. (2012). Coverage properties of confidence
#' intervals for generalized additive model components. *Scandinavian
#' Journal of Statistics*, 39(1), 53-74.
#' \doi{10.1111/j.1467-9469.2011.00760.x}
#'
#' Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R*
#' (2nd ed.). Chapman and Hall/CRC. \doi{10.1201/9781315370279}
#'
#' @seealso [estimate_surfaces()] to estimate the interactions over the
#'   surfaces, [simulate_surfaces()] to plan a gradient design.
#'
#' @examples
#' # Two stressors along gradients of five levels, two jars per combination
#' jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
#'                     copper = c(0, 5, 10, 20, 40), jar = 1:2)
#' withr::with_seed(1, {
#'   jars$biomass <- stats::rgamma(nrow(jars), shape = 25,
#'     scale = 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
#'                       0.002 * jars$temperature * jars$copper) / 25)
#' })
#' design <- describe_design(jars, c("temperature", "copper"),
#'   control = c(temperature = "0", copper = "0"))
#' # The residual checks need DHARMa; they are off here only so that the
#' # example runs without it
#' fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
#'                     quiet = TRUE)
#' fit
#' @export
fit_surfaces <- function(data, responses, design, families = NULL, trials = NULL,
                         interaction = "smooth", k = NULL, adapt_k = TRUE,
                         residual_checks = TRUE, n_sim_residuals = 500L, seed = NULL,
                         quiet = FALSE) {
  check_data_frame(data, allow_empty = FALSE)
  data <- as_plain_data_frame(data)
  check_design_object(design)
  surf_check_problems(design)
  surf_check_design(design)
  responses <- check_responses(data, responses, design)
  trials <- check_response_map(trials, responses, data, "trials")
  check_not_internal(c(responses, unname(trials)), "responses and trials")
  families <- surf_check_families(families, responses)
  check_choice(interaction, c("shrink", "smooth"))
  k <- surf_check_k(k)
  check_flag(adapt_k)
  check_flag(residual_checks)
  check_number(n_sim_residuals, lower = 50)
  check_seed(seed)
  check_flag(quiet)
  for (r in names(trials)) {
    check_binomial_response(data, r, trials[[r]])
  }
  if (residual_checks) {
    check_installed(
      "DHARMa",
      "run the residual checks (or set `residual_checks = FALSE` to skip them)",
      version = dharma_version
    )
  }
  frame <- surf_frame(data, design)
  seed_given <- !is.null(seed)
  seed <- resolve_seed(seed)
  opts <- list(interaction = interaction, k = k, adapt_k = adapt_k,
               residual_checks = residual_checks, n_sim = as.integer(n_sim_residuals))
  fits <- withr::with_seed(seed, lapply(responses, function(r) {
    if (!quiet) {
      message(sprintf("Fitting the surface of '%s'.", r))
    }
    trials_col <- if (r %in% names(trials)) trials[[r]] else NULL
    surf_fit_one(frame, r, design, families, trials_col, opts)
  }))
  names(fits) <- responses
  structure(
    list(fits = fits, design = design, data = data,
         settings = list(responses = responses, trials = trials, interaction = interaction,
                         k = k, adapt_k = adapt_k, residual_checks = residual_checks,
                         n_sim_residuals = as.integer(n_sim_residuals), seed = seed,
                         seed_given = seed_given,
                         families = if (is.null(families)) NULL else names(families),
                         versions = analysis_versions(c("mgcv",
                                                        if (residual_checks) "DHARMa")))),
    class = "must_surface_fit"
  )
}

#' Estimate interactions over response surfaces
#'
#' Estimates, at every point of a grid over the two stressor gradients, the
#' interaction under each null model, from the surfaces fitted by
#' [fit_surfaces()]. The net deviation at a point with levels x1 and x2
#' (the default) comes from the fitted means of the control (c1, c2), of
#' each stressor alone (x1, c2) and (c1, x2) and of their combination (x1,
#' x2), with the formulas of [estimate_interactions()]. The local
#' interaction (`type = "local"`, Madge Pimentel et al. 2025) takes the
#' point itself as the control and a small increase of each stressor as its
#' stress: it measures how the effect of each stressor changes with the
#' level of the other there, needs neither the control nor each stressor
#' alone, and is summarised by its average over the observations. Intervals
#' and tests are simultaneous over the surface, so that the regions where an
#' interaction is detected hold as a whole, and each point gets the class of
#' Piggott et al. (2015) and, with an equivalence margin, a verdict.
#'
#' @param fit A `must_surface_fit` object from [fit_surfaces()].
#' @param null_models Null models: any of `"AD"`, `"MU"`, `"BL"`, `"DO"`
#'   and `"SAM"`, as in [estimate_interactions()]; with `type = "local"`,
#'   `"AD"` and `"MU"` (see "Local interactions"). Default `c("AD", "MU")`.
#' @param type `"net"` (default) for the net deviation of each combination
#'   from the null models, measured from the control, or `"local"` for the
#'   local interaction at each point (see "Local interactions"), which also
#'   suits designs without control units, such as a Latin hypercube. Which
#'   one answers the question is a scientific decision: the net deviation
#'   says how the combination differs from what the stressors alone predict,
#'   the local interaction how the effect of each stressor changes with the
#'   other.
#' @param n_grid Number of levels of each stressor in the grid, from its
#'   smallest to its largest observed level (for the net deviations, the
#'   control is added if it falls between). Default 40.
#' @param n_sim Number of draws from the approximate posterior distribution
#'   of the model coefficients. Default 2000.
#' @param alpha Level of the simultaneous tests: a point has a detected
#'   interaction when the simultaneous `1 - alpha` band excludes zero.
#'   Default 0.05.
#' @param margin `NULL` (default) or a positive equivalence margin for the
#'   relative deviation of the net deviations: a point is equivalent to the
#'   null model when the simultaneous `1 - 2 alpha` band of its relative
#'   deviation lies within `(-margin, margin)`. Local interactions have no
#'   relative scale and take no margin.
#' @param sensitivity `NULL` (default) or the names of responses whose
#'   increase means sensitivity (mortality, damage), as in
#'   [estimate_interactions()]: binomial responses are analysed through
#'   their complement (1 - p), and for others only AD is estimated.
#' @param overall If `TRUE` (default) and a `by` group has two or more
#'   sampling times after the baseline, adds the average over those times
#'   (`time = "overall"`).
#' @param too_far `NULL` (default) or a positive number: points of the grid
#'   farther than this from every observed combination of levels, with both
#'   gradients scaled to the unit interval (as in [mgcv::exclude.too.far()]),
#'   are left out (status `"outside"`), and, for the net deviations, so are
#'   the points whose control lines are. With `NULL`, the distance is the
#'   largest distance from a point of the grid inside the convex hull of the
#'   observed combinations to the nearest of them (and at least half the
#'   diagonal of the widest gaps between consecutive levels of each
#'   stressor): nothing is left out of the region that the design covers (a
#'   complete grid of combinations, a Latin hypercube), while regions beyond
#'   it (a corner that was not tested) are.
#' @param sam_shape Shape of the stress addition model, as in
#'   [estimate_interactions()]. Default 3.2.
#' @param seed `NULL` (default) or a whole number. The draws use this seed
#'   through [withr::with_seed()]; with `NULL`, a seed is drawn from the
#'   session's random number stream and stored in `settings$seed`.
#'
#' @return An object of class `must_surfaces`, a list with:
#'   * `grid`: one row per response, `by` group, sampling time, null model
#'     and grid point: `response`, `context` and the `by` columns, `time`
#'     (`NA` without sampling times, `"overall"` for the average), the two
#'     stressor columns, `null_model`, `scale`, `status` (`"ok"`,
#'     `"control"` on the lines where a stressor is at its control and the
#'     net deviation is zero, `"outside"`, `"not_estimable"` or
#'     `"not_applicable"`), `estimate`, `se`, `lower` and `upper` (the
#'     simultaneous band), `lower_pointwise` and `upper_pointwise`,
#'     `p_value` (pointwise) and `p_simultaneous`; for the net deviations,
#'     `relative` (the relative deviation), `single_a`, `single_b` and
#'     `combined` (the effects that [classify_interactions()] codes),
#'     `code_a`, `code_b`, `code_combined`, `code_interaction`, `class` and,
#'     with a `margin`, `verdict`; for the local interactions, `slope_a` and
#'     `slope_b` (the slope of each stressor at the point, on the scale of
#'     the null model), `code_a`, `code_b`, `code_interaction` and `class`.
#'   * `surfaces`: one row per response, group, time and null model, with
#'     the number of points estimated (`n_points`), the simultaneous
#'     critical value (`critical`), `p_global` (the test that there is no
#'     interaction anywhere on the surface), the share of the surface with a
#'     detected interaction (`detected`, `detected_positive`,
#'     `detected_negative`), the share in each class (`share_AD`,
#'     `share_plusS`, `share_minusS`, `share_plusA`, `share_minusA`) and,
#'     with a `margin`, in each verdict, and the largest interaction
#'     (`max_estimate` and where it is), with `status` and `reason`. For the
#'     local interactions, also the average interaction over the
#'     observations (`average`, `average_se`, `average_lower`,
#'     `average_upper` and `average_p_value`: a `1 - alpha` interval and a
#'     two-sided p-value) and the number of observations averaged
#'     (`n_observations`).
#'   * `fit`, `settings` (the arguments, with `type`, and the seed).
#'
#' @details
#' **Interaction at each point.** At a point (x1, x2) the four means of a
#' two-stressor contrast set are those of the surface at the control, at
#' each stressor alone along its gradient and at the combination: the
#' interaction is that of [estimate_interactions()] for that set (AD: the
#' combined effect minus the sum of the single effects; MU: the same on the
#' log scale; BL and SAM: on the scale relative to the control; DO: the
#' combination compared with its strongest stressor). Where one stressor is
#' at its control the interaction is zero (status `"control"`).
#'
#' **Local interactions.** For two gradients, Madge Pimentel et al. (2025)
#' take the observed levels as the control and a small increase of each
#' stressor as its stress: the interaction of those four means, divided by
#' the product of the increases, tends to the cross derivative of the
#' surface, the rate at which the slope of each stressor changes with the
#' level of the other, on the response scale under AD and on the log scale
#' under MU. It is zero everywhere when the null model holds over the
#' surface, it needs neither the control nor each stressor alone, so that it
#' suits a Latin hypercube or any other design spread over the two
#' gradients, and it is in units of that scale per unit of each stressor.
#' It is computed by central differences with increases of 0.1% of the
#' observed range of each stressor (Madge Pimentel et al. use forward
#' increases of 0.01%; both approximate the same derivative), and the slope
#' of each stressor from the same four means; near the edges of the
#' observed ranges the four means stay within them. A negative local
#' interaction where both slopes are negative steepens the decline of each
#' stressor as the other increases: with the codes of the slopes as the
#' single effects, the classes of [classify_interactions()] say so (`"-S"`),
#' and a positive one there flattens it (`"-A"`). The average of the local
#' interactions at the observations (each combination weighted by its
#' number of observations; over the times, the average of those of each
#' time) is the summary that Madge Pimentel et al. recommend, with its
#' interval from the same draws. Bliss independence (BL) has the same local
#' interaction as MU. The dominance model (DO) has none: for two gradients
#' its estimate is the slope of the weaker stressor divided by the increase
#' of the other, so its size depends on the increase. Nor has the stress
#' addition model (SAM), whose general stress is not differentiable at the
#' reference.
#'
#' Net deviations and local interactions answer different questions. Under
#' AD and MU, the net deviation of a combination is the local interaction
#' accumulated over the rectangle between the control and that combination:
#' a local interaction confined to high doses makes the net deviations of
#' all the combinations beyond them differ from zero, and a net deviation
#' can be detected where the local interaction is not.
#'
#' **Simultaneous inference.** The coefficients are drawn from their
#' approximate posterior distribution (multivariate normal with the
#' covariance corrected for smoothing parameter uncertainty, Wood et al.
#' 2016), and every quantity is computed at every point for every draw. For
#' each surface and null model, the simultaneous critical value is the `1 -
#' alpha` quantile, over the draws, of the largest standardized deviation
#' from the estimate across the points of the surface (Ruppert et al. 2003;
#' Simpson 2018), and the band is the estimate plus or minus that value
#' times the standard error. A point has a detected interaction when the
#' band excludes zero, and `p_simultaneous` is the share of the draws whose
#' largest standardized deviation exceeds that of the point: the regions
#' where an interaction is detected then hold jointly over the surface, with
#' a probability of about `alpha` of marking any point when there is no
#' interaction anywhere. Where an interaction exists, how closely the bands
#' follow the true surface depends on the penalty of the interaction in
#' [fit_surfaces()]: with its default, `interaction = "smooth"`, a detected
#' region can extend beyond the true one towards the controls (see
#' "Interaction smooth" there). Pointwise intervals and p-values are given as well,
#' but tests at hundreds of points mark false regions in about `alpha` of
#' the surface. The single and combined effects are tested in the same way
#' (the single effects over the levels of their stressor), and each point
#' gets the class of [classify_interactions()] from those codes.
#'
#' @section Assumptions:
#' * The surface is smooth: an interaction confined to a sharp region
#'   narrower than the spacing of the levels cannot be resolved, and a
#'   detected region may extend somewhat beyond an abrupt edge of the true
#'   one. How far the bands can be trusted also depends on how
#'   [fit_surfaces()] penalizes the interaction (its `interaction`
#'   argument).
#' * With `interaction = "shrink"` in [fit_surfaces()], only the null model
#'   of the scale of the link (the multiplicative model for a log link,
#'   simple addition for an identity link) is tested without bias; for the
#'   others a warning says so (see "Interaction smooth" there).
#' * For the net deviations, the control lines (one stressor at its
#'   control along the gradient of the other) must be observed: the
#'   interaction at a point is measured against them. The local
#'   interactions do not use them.
#' * Local interactions are derivatives of a penalized smooth: where the
#'   true surface bends sharply, the smooth flattens them, and their bands
#'   contain the whole true surface less often than those of the net
#'   deviations. Under a null model other than the one of the scale of the
#'   link (simple addition with a log link), they also depend on how well
#'   the interaction smooth follows the curvature that the null model
#'   implies on that scale: in simulated Latin hypercubes of 40 units with
#'   strong effects, the simultaneous band marked a point where there was no
#'   interaction in 16% of the experiments. Their average over the
#'   observations is the more robust summary (2.5% there), and
#'   [simulate_surfaces()] tells how a planned design behaves.
#' * Intervals are approximately Bayesian (Marra and Wood 2012) and
#'   conditional on the random effects at zero.
#'
#' @references
#' Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
#' J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B. (2025).
#' Hypothesis-driven research on multiple stressors: An analytical framework
#' for stressor interactions. *Ecology and Evolution*, 15, e71959.
#' \doi{10.1002/ece3.71959}
#'
#' Marra, G., & Wood, S. N. (2012). Coverage properties of confidence
#' intervals for generalized additive model components. *Scandinavian
#' Journal of Statistics*, 39(1), 53-74.
#' \doi{10.1111/j.1467-9469.2011.00760.x}
#'
#' Piggott, J. J., Townsend, C. R., & Matthaei, C. D. (2015).
#' Reconceptualizing synergism and antagonism among multiple stressors.
#' *Ecology and Evolution*, 5(7), 1538-1547. \doi{10.1002/ece3.1465}
#'
#' Ruppert, D., Wand, M. P., & Carroll, R. J. (2003). *Semiparametric
#' Regression*. Cambridge University Press. \doi{10.1017/CBO9780511755453}
#'
#' Simpson, G. L. (2018). Modelling palaeoecological time series using
#' generalised additive models. *Frontiers in Ecology and Evolution*, 6,
#' 149. \doi{10.3389/fevo.2018.00149}
#'
#' Wood, S. N., Pya, N., & Säfken, B. (2016). Smoothing parameter and model
#' selection for general smooth models. *Journal of the American
#' Statistical Association*, 111(516), 1548-1563.
#' \doi{10.1080/01621459.2016.1180986}
#'
#' @seealso [plot.must_surfaces()] to draw them.
#'
#' @examples
#' jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
#'                     copper = c(0, 5, 10, 20, 40), jar = 1:2)
#' withr::with_seed(1, {
#'   jars$biomass <- stats::rgamma(nrow(jars), shape = 25,
#'     scale = 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
#'                       0.002 * jars$temperature * jars$copper) / 25)
#' })
#' design <- describe_design(jars, c("temperature", "copper"),
#'   control = c(temperature = "0", copper = "0"))
#' fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
#'                     quiet = TRUE)
#' surf <- estimate_surfaces(fit, null_models = c("AD", "MU"), n_grid = 20,
#'                           n_sim = 500, seed = 1)
#' surf
#' plot(surf, null_model = "MU")
#'
#' # Local interactions: how the effect of each stressor changes with the
#' # level of the other at each point, and their average over the jars
#' local <- estimate_surfaces(fit, null_models = "MU", type = "local", n_grid = 20,
#'                            n_sim = 500, seed = 1)
#' local$surfaces[, c("null_model", "p_global", "average", "average_lower",
#'                    "average_upper")]
#' plot(local)
#' @export
estimate_surfaces <- function(fit, null_models = c("AD", "MU"), type = "net", n_grid = 40L,
                              n_sim = 2000L, alpha = 0.05, margin = NULL, sensitivity = NULL,
                              overall = TRUE, too_far = NULL, sam_shape = 3.2, seed = NULL) {
  if (!inherits(fit, "must_surface_fit")) {
    abort_input("`fit` must be the output of fit_surfaces().")
  }
  check_choice(type, c("net", "local"))
  null_models <- surf_check_null_models(null_models, type)
  check_number(n_grid, lower = 5)
  check_number(n_sim, lower = 100)
  check_number(alpha, lower = 0, upper = 0.5, include_lower = FALSE, include_upper = FALSE)
  check_number(margin, lower = 0, include_lower = FALSE, allow_null = TRUE)
  if (identical(type, "local") && !is.null(margin)) {
    abort_input(paste(
      "`margin` is a margin for the relative deviation of the net deviations (type =",
      "\"net\"); local interactions have no relative scale: leave it NULL."
    ))
  }
  surf_check_control(fit$design, type)
  sensitivity <- check_sensitivity(sensitivity, names(fit$fits))
  check_flag(overall)
  check_number(too_far, lower = 0, include_lower = FALSE, allow_null = TRUE)
  check_number(sam_shape, lower = 0, include_lower = FALSE)
  check_seed(seed)
  seed_given <- !is.null(seed)
  seed <- resolve_seed(seed)
  opts <- list(null_models = null_models, type = type, n_grid = as.integer(n_grid),
               n_sim = as.integer(n_sim), alpha = alpha, margin = margin, overall = overall,
               too_far = too_far, sam_shape = sam_shape)
  parts <- withr::with_seed(seed, lapply(names(fit$fits), function(r) {
    surf_estimate_response(fit, r, opts, sensitive = r %in% sensitivity)
  }))
  mismatch <- surf_shrink_mismatch(fit, null_models, sensitivity)
  if (!is.null(mismatch)) {
    warning(warningCondition(surf_shrink_message(mismatch), class = "must_warning_shrink",
                             call = sys.call()))
  }
  structure(
    list(
      grid = surf_bind_rows(lapply(parts, `[[`, "grid")),
      surfaces = surf_bind_rows(lapply(parts, `[[`, "surfaces")),
      fit = fit,
      settings = c(opts, list(sensitivity = sensitivity, seed = seed, seed_given = seed_given,
                              shrink_mismatch = mismatch,
                              versions = analysis_versions("mgcv")))
    ),
    class = "must_surfaces"
  )
}

# Responses and null models whose interactions `interaction = "shrink"`
# biases. That penalty pulls each surface towards no interaction on the scale
# of its link, which is the null model of simple addition for an identity link
# and of the multiplicative model (and Bliss independence) for a log link, and
# of none of them for other links: under any other null model, a weak or null
# interaction is pulled towards the deviation that the link's null model
# implies (in simulations, a quarter of the experiments without interaction
# under AD with a log link found one; see fit_surfaces()). NULL if none.
surf_shrink_mismatch <- function(fit, null_models, sensitivity) {
  if (!identical(fit$settings$interaction, "shrink")) {
    return(NULL)
  }
  rows <- list()
  for (r in names(fit$fits)) {
    f <- fit$fits[[r]]
    if (!identical(f$status, "ok")) next
    family <- f$model$family$family
    proportion <- !is.null(f$trials) || family %in% c("binomial", "quasibinomial") ||
      startsWith(family, "Beta regression")
    sensitive <- r %in% sensitivity
    used <- if (sensitive && !proportion) intersect(null_models, "AD") else null_models
    link <- f$model$family$link
    aligned <- switch(link,
                      identity = "AD",
                      log = if (sensitive && proportion) character() else c("MU", "BL"),
                      character())
    bad <- setdiff(used, aligned)
    if (length(bad) > 0L) {
      rows[[length(rows) + 1L]] <- data.frame(response = r, link = link, null_model = bad,
                                              stringsAsFactors = FALSE)
    }
  }
  bind_rows_base(rows)
}

surf_shrink_message <- function(mismatch) {
  pairs <- unique(paste0(mismatch$null_model,
                         ifelse(is.na(mismatch$response), "",
                                paste0(" for '", mismatch$response, "'")),
                         " (", mismatch$link, " link)"))
  paste(
    "The surfaces were fitted with `interaction = \"shrink\"`, which pulls each one",
    "towards no interaction on the scale of its link, and that is not the scale of",
    sprintf("%s: there, interactions are found where there are none (with weak",
            format_items(pairs, max = 4L)),
    "effects, in a quarter of simulated experiments with no interaction under AD and",
    "a log link). To test these null models, fit the surfaces with",
    "`interaction = \"smooth\"`."
  )
}

# Rows of data frames whose columns may differ (those of a response whose
# model failed have only its status and reason): the missing columns are NA,
# in the order of the data frame with the most columns.
surf_bind_rows <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  if (length(x) == 0L) {
    return(NULL)
  }
  cols <- names(x[[which.max(vapply(x, ncol, integer(1)))]])
  cols <- c(cols, setdiff(unique(unlist(lapply(x, names))), cols))
  bind_rows_base(lapply(x, function(d) {
    for (cl in setdiff(cols, names(d))) {
      d[[cl]] <- rep(NA, nrow(d))
    }
    d[, cols, drop = FALSE]
  }))
}

# Checks ----------------------------------------------------------------------

# Problems of the design that also invalidate a surface: not the lack of
# contrast sets of a factorial analysis, which a surface does not use.
surf_check_problems <- function(design, call = sys.call(-1)) {
  checks <- design$checks
  problems <- checks[checks$severity == "problem" & checks$check != "identifiable_sets", ,
                     drop = FALSE]
  if (nrow(problems) > 0L) {
    abort_input(paste(
      "The design has problems that make the model invalid; fix them first:",
      paste0("\n* ", problems$message, collapse = "")
    ), call = call)
  }
  invisible(TRUE)
}

# The net deviations are measured against the control of each stressor:
# without it in the data, only the local interactions can be estimated.
surf_check_control <- function(design, type, how = "type = \"local\"",
                               call = sys.call(-1)) {
  spec <- design$spec
  absent <- spec$stressors[!control_observed(spec)]
  if (identical(type, "net") && length(absent) > 0L) {
    abort_input(sprintf(
      paste(
        "The control%s of %s %s not in the data: the net deviations from the null",
        "models would extrapolate the surface to %s. Estimate local interactions",
        "instead (%s), which need no control."
      ),
      if (length(absent) > 1L) "s" else "",
      and_list(sprintf("'%s' (%s)", absent, spec$control[absent])),
      if (length(absent) > 1L) "are" else "is",
      if (length(absent) > 1L) "them" else "it",
      how
    ), call = call)
  }
  invisible(TRUE)
}

surf_check_design <- function(design, call = sys.call(-1)) {
  spec <- design$spec
  if (length(spec$stressors) != 2L) {
    abort_input(sprintf(
      "A response surface needs exactly two stressors; the design has %d.",
      length(spec$stressors)
    ), call = call)
  }
  for (s in spec$stressors) {
    num <- suppressWarnings(as.numeric(spec$levels[[s]]))
    if (anyNA(num)) {
      abort_input(sprintf(
        "A response surface needs numeric levels: those of '%s' are not numbers.", s
      ), call = call)
    }
    if (length(num) < 3L) {
      abort_input(sprintf(
        paste(
          "A response surface needs at least three levels of each stressor (five or more",
          "are better); '%s' has %d."
        ), s, length(num)
      ), call = call)
    }
  }
  if (!is.null(spec$shared)) {
    abort_input(paste(
      "Response surfaces do not use rows shared among `by` groups (`shared`):",
      "describe the design without it."
    ), call = call)
  }
  baseline <- baseline_times(spec)
  if (!is.null(baseline) && !setequal(baseline[[1L]], baseline[[2L]])) {
    abort_input(paste(
      "Response surfaces need a `baseline` common to both stressors: each time after",
      "it has one surface."
    ), call = call)
  }
  invisible(TRUE)
}

surf_check_families <- function(families, responses, call = sys.call(-1)) {
  if (is.null(families)) {
    return(NULL)
  }
  if (!is.list(families) || is_family(families) || length(families) == 0L ||
      is.null(names(families)) || any(!nzchar(names(families))) ||
      !all(vapply(families, is_family, logical(1)))) {
    abort_input(paste(
      "`families` must be NULL or a named list of family objects, e.g.",
      "`list(gamma = stats::Gamma(\"log\"), nb = mgcv::nb())`."
    ), call = call)
  }
  quasi <- vapply(families, function(f) startsWith(f$family, "quasi"), logical(1))
  if (any(quasi) && length(families) > 1L) {
    abort_input(paste(
      "Quasi families have no AIC to compare them with other candidates: give them",
      "alone in `families`."
    ), call = call)
  }
  families
}

surf_check_k <- function(k, call = sys.call(-1)) {
  out <- list(s = 10L, ti = 5L)
  if (is.null(k)) {
    return(out)
  }
  if (!is.list(k) || is.null(names(k)) || !all(names(k) %in% c("s", "ti"))) {
    abort_input("`k` must be NULL or a list with `s` and/or `ti`, e.g. `list(s = 6, ti = 4)`.",
                call = call)
  }
  for (n in names(k)) {
    check_number(k[[n]], lower = 3, arg = paste0("k$", n), call = call)
    out[[n]] <- as.integer(round(k[[n]]))
  }
  out
}

surf_check_null_models <- function(null_models, type = "net", call = sys.call(-1)) {
  allowed <- c("AD", "MU", "BL", "DO", "SAM")
  if (!is.character(null_models) || length(null_models) == 0L || anyNA(null_models) ||
      anyDuplicated(null_models) > 0L) {
    abort_input(sprintf("`null_models` must be distinct names among %s.",
                        format_items(quote_items(allowed), max = Inf)), call = call)
  }
  if (identical(type, "local")) {
    why <- c(
      BL = paste(
        "Bliss independence (BL) expects the same combined responses as the multiplicative",
        "model, and their local interactions are the same: use \"MU\"."
      ),
      DO = paste(
        "The dominance model (DO) has no local interaction: for two gradients, its",
        "estimate with small increments (Madge Pimentel et al. 2025) is the slope of the",
        "weaker stressor divided by the increment of the other, so its size depends on",
        "the increment."
      ),
      SAM = paste(
        "The stress addition model (SAM) has no local interaction: the general stress",
        "is not differentiable where a stressor starts to act, which is every point of",
        "the surface when it is the reference."
      ),
      CA = paste(
        "Concentration addition (CA) is not estimated over response surfaces."
      )
    )
    bad <- intersect(null_models, names(why))
    if (length(bad) > 0L) {
      abort_input(paste(
        "Local interactions (type = \"local\") are estimated under the simple addition",
        "(\"AD\") and multiplicative (\"MU\") null models only.", why[[bad[[1L]]]]
      ), call = call)
    }
  }
  if ("CA" %in% null_models) {
    abort_input(paste(
      "Concentration addition is not yet estimated over response surfaces: it needs the",
      "inverse of each stressor's curve along the control lines. Use the factorial",
      "workflow (estimate_interactions()) for ray designs."
    ), call = call)
  }
  bad <- setdiff(null_models, allowed)
  if (length(bad) > 0L) {
    abort_input(sprintf("Unknown null model%s %s; use %s.", if (length(bad) > 1L) "s" else "",
                        format_items(quote_items(bad), max = Inf),
                        format_items(quote_items(allowed), max = Inf)), call = call)
  }
  null_models
}

# Data and models -----------------------------------------------------------------

# Model frame of a surface design: the numeric stressors (.s1, .s2), the mean
# of each group and time (.level), the surface each row belongs to (.surf, an
# ordered factor whose first level, "(none)", holds the baseline rows, which
# get no smooths; surf_fit_one() makes it unordered when no rows are
# baseline), the units and the random groups.
surf_frame <- function(data, design) {
  spec <- design$spec
  frame <- design_model_frame(data, design)
  frame$.s1 <- as.numeric(as.character(data[[spec$stressors[[1L]]]]))
  frame$.s2 <- as.numeric(as.character(data[[spec$stressors[[2L]]]]))
  time <- as.character(frame$.time)
  baseline <- baseline_times(spec)
  before <- if (is.null(baseline)) rep(FALSE, nrow(frame)) else time %in% baseline[[1L]]
  # Groups and times in the order of the design, labelled L1, L2, ... (the
  # means) and S1, S2, ... (the surfaces, after the baseline).
  time_levels <- if (is.factor(frame$.time)) levels(frame$.time) else NA_character_
  key <- paste_key(frame$.context, time)
  combos <- unique(data.frame(context = frame$.context, time = time, before = before,
                              key = key, stringsAsFactors = FALSE))
  combos <- combos[order(match(combos$context, unique(design$cells$context)),
                         match(combos$time, time_levels)), , drop = FALSE]
  combos$level <- paste0("L", seq_len(nrow(combos)))
  combos$surface <- NA_character_
  combos$surface[!combos$before] <- paste0("S", seq_len(sum(!combos$before)))
  at <- match(key, combos$key)
  frame$.level <- factor(combos$level[at], levels = combos$level)
  frame$.surf <- factor(ifelse(before, "(none)", combos$surface[at]),
                        levels = c("(none)", combos$surface[!combos$before]), ordered = TRUE)
  attr(frame, "surfaces") <- combos
  frame
}

# Text of the model formula: one surface per level of .surf (or a single
# surface without `by`), the means of the groups and times, and the random
# intercepts.
surf_formula <- function(frame, design, response, trials_col, kk, interaction) {
  spec <- design$spec
  ks <- c(kk$s1, kk$s2)
  kt <- c(kk$t1, kk$t2)
  single <- !any(frame$.surf == "(none)") && nlevels(droplevels(frame$.surf)) == 1L
  by <- if (single) "" else ", by = .surf"
  lhs <- if (is.null(trials_col)) {
    backtick(response)
  } else {
    sprintf("cbind(%s, %s - %s)", backtick(response), backtick(trials_col), backtick(response))
  }
  terms <- c(
    if (nlevels(droplevels(frame$.level)) > 1L) ".level" else "1",
    sprintf("s(.s1%s, k = %d)", by, ks[[1L]]),
    sprintf("s(.s2%s, k = %d)", by, ks[[2L]]),
    sprintf("ti(.s1, .s2%s, k = c(%d, %d), bs = \"%s\")", by, kt[[1L]], kt[[2L]],
            if (identical(interaction, "shrink")) "cs" else "cr")
  )
  random <- surf_random_terms(frame, design)
  paste(lhs, "~", paste(c(terms, random), collapse = " + "))
}

surf_random_terms <- function(frame, design) {
  out <- character()
  groups <- design$groups
  if (!is.null(groups) && any(groups$random)) {
    for (g in groups$group[groups$random]) {
      out <- c(out, sprintf("s(%s, bs = \"re\")", backtick(group_column(g))))
    }
  }
  if (!is.null(design$spec$unit) && any(table(frame$.unit) > 1L)) {
    out <- c(out, "s(.unit, bs = \"re\")")
  }
  out
}

# Candidate distributions of a response, as in fit_responses().
surf_default_families <- function(y, binomial) {
  if (binomial) {
    return(list(binomial = stats::binomial(link = "logit")))
  }
  y <- y[is.finite(y)]
  whole <- length(y) > 0L && all(y >= 0) && all(abs(y - round(y)) < sqrt(.Machine$double.eps))
  if (whole) {
    list(poisson = stats::poisson(link = "log"), negative.binomial = mgcv::nb(link = "log"))
  } else if (length(y) > 0L && all(y > 0)) {
    list(gaussian = stats::gaussian(), gamma = stats::Gamma(link = "log"))
  } else if (length(y) > 0L && all(y >= 0)) {
    list(gaussian = stats::gaussian(), tweedie = mgcv::tw(link = "log"))
  } else {
    list(gaussian = stats::gaussian())
  }
}

# Largest basis dimension of the smooth of each stressor: its number of
# levels, the smallest over the surfaces.
surf_caps <- function(d) {
  rows <- d[d$.surf != "(none)", , drop = FALSE]
  if (nrow(rows) == 0L) rows <- d
  surf <- droplevels(factor(as.character(rows$.surf)))
  count <- function(x) min(tapply(x, surf, function(v) length(unique(v))))
  list(s1 = count(rows$.s1), s2 = count(rows$.s2))
}

surf_fit_one <- function(frame, response, design, families, trials_col, opts) {
  keep <- is.finite(frame[[response]])
  if (!is.null(trials_col)) {
    keep <- keep & is.finite(frame[[trials_col]])
  }
  d <- frame[keep, , drop = FALSE]
  if (nrow(d) == 0L) {
    return(list(response = response, status = "failed",
                reason = "The response has no non-missing values.", model = NULL,
                selection = NULL, checks_passed = NA, formula = NA_character_, n_obs = 0L,
                trials = trials_col))
  }
  attr(d, "surfaces") <- attr(frame, "surfaces")
  d$.level <- droplevels(d$.level)
  d$.unit <- droplevels(factor(d$.unit))
  if (!any(d$.surf == "(none)")) {
    # Without baseline rows, every surface gets its smooths: mgcv drops the
    # unused level "(none)", and the first level of an ordered `by` factor
    # would get none.
    d$.surf <- droplevels(factor(as.character(d$.surf),
                                 levels = setdiff(levels(d$.surf), "(none)")))
  }
  caps <- surf_caps(d)
  kk <- list(s1 = min(opts$k$s, caps$s1), s2 = min(opts$k$s, caps$s2),
             t1 = min(opts$k$ti, caps$s1), t2 = min(opts$k$ti, caps$s2))
  formula_of <- function(kk) surf_formula(d, design, response, trials_col, kk, opts$interaction)
  formula_text <- formula_of(kk)
  candidates <- if (is.null(families)) {
    surf_default_families(d[[response]], !is.null(trials_col))
  } else {
    families
  }
  observed <- d[[response]]
  trials <- if (is.null(trials_col)) NULL else d[[trials_col]]
  rows <- list()
  models <- list()
  for (n in names(candidates)) {
    m <- surf_gam(formula_text, d, candidates[[n]])
    row <- data.frame(family = n, link = candidates[[n]]$link, converged = FALSE,
                      aic = NA_real_, p_uniformity = NA_real_, p_dispersion = NA_real_,
                      p_zero_inflation = NA_real_, n_tests_passed = NA_integer_,
                      residuals_ok = NA, selected = FALSE, message = "",
                      stringsAsFactors = FALSE)
    if (inherits(m, "error")) {
      row$message <- conditionMessage(m)
    } else {
      row$converged <- isTRUE(m$converged)
      row$aic <- tryCatch(stats::AIC(m), error = function(e) NA_real_)
      notes <- character()
      if (!row$converged) notes <- "The fit did not converge."
      if (row$converged && opts$residual_checks) {
        checks <- surf_residual_tests(m, observed, trials, opts$n_sim)
        row$p_uniformity <- checks$p_uniformity
        row$p_dispersion <- checks$p_dispersion
        row$p_zero_inflation <- checks$p_zero_inflation
        row$n_tests_passed <- checks$n_passed
        row$residuals_ok <- checks$ok
        notes <- c(notes, checks$message)
      }
      row$message <- paste(unique(notes[nzchar(notes)]), collapse = " | ")
    }
    rows[[n]] <- row
    models[[n]] <- m
  }
  selection <- bind_rows_base(unname(rows))
  fallback <- if (is.null(families) && setequal(names(candidates), c("poisson", "negative.binomial"))) {
    "poisson"
  } else {
    character()
  }
  quasi_alone <- length(candidates) == 1L && startsWith(candidates[[1L]]$family, "quasi")
  chosen <- if (quasi_alone) {
    # A quasi family given alone has no AIC to compare and cannot be simulated
    # for the residual checks: it is used if it converges.
    if (isTRUE(selection$converged[[1L]])) {
      list(best = 1L, checks_passed = NA, notes = paste(
        "Quasi-likelihood family given alone: selected without AIC, and without residual",
        "checks, which need responses simulated from the model."
      ))
    } else {
      list(best = NA_integer_, checks_passed = NA, notes = character())
    }
  } else {
    select_candidate(selection, opts$residual_checks, has_boundary = FALSE,
                     fallback = fallback)
  }
  base <- list(response = response, status = "failed", reason = "", model = NULL,
               selection = selection, checks_passed = NA, formula = formula_text,
               n_obs = nrow(d), trials = trials_col)
  if (is.na(chosen$best)) {
    base$reason <- paste(c("No candidate distribution could be fitted.",
                           unique(selection$message[nzchar(selection$message)])),
                         collapse = " ")
    return(base)
  }
  best <- chosen$best
  name <- selection$family[[best]]
  family <- candidates[[name]]
  model <- models[[name]]
  checks_passed <- chosen$checks_passed
  notes <- chosen$notes
  # Binomial counts more dispersed than the binomial allows: the quasi-binomial
  # estimates the dispersion.
  if (is.null(families) && !is.null(trials_col)) {
    dispersion <- sum(stats::residuals(model, type = "pearson")^2) / model$df.residual
    p_dispersion <- selection$p_dispersion[[best]]
    over <- is.finite(dispersion) && dispersion > 1 &&
      (!opts$residual_checks || (is.finite(p_dispersion) && p_dispersion < 0.05))
    if (over) {
      quasi <- surf_gam(formula_text, d, stats::quasibinomial(link = "logit"))
      if (!inherits(quasi, "error")) {
        family <- stats::quasibinomial(link = "logit")
        model <- quasi
        name <- "quasibinomial"
        checks_passed <- NA
        notes <- c(notes, sprintf(paste(
          "The binomial was overdispersed (Pearson dispersion %.2f%s): the quasi-binomial,",
          "which estimates the dispersion, was used; it cannot be checked by simulation."
        ), dispersion, if (opts$residual_checks) {
          sprintf("; DHARMa dispersion test p = %.3g", p_dispersion)
        } else {
          ""
        }))
        selection <- rbind(selection, data.frame(
          family = "quasibinomial", link = "logit", converged = isTRUE(quasi$converged),
          aic = NA_real_, p_uniformity = NA_real_, p_dispersion = NA_real_,
          p_zero_inflation = NA_real_, n_tests_passed = NA_integer_, residuals_ok = NA,
          selected = FALSE, message = "", stringsAsFactors = FALSE
        ))
        best <- nrow(selection)
      }
    }
  }
  selection$selected <- seq_len(nrow(selection)) == best
  # Bases that seem too small are enlarged.
  st <- design$spec$stressors
  labels <- c(s1 = sprintf("s(%s)", st[[1L]]), s2 = sprintf("s(%s)", st[[2L]]),
              t1 = sprintf("ti(%s, %s), margin of %s", st[[1L]], st[[2L]], st[[1L]]),
              t2 = sprintf("ti(%s, %s), margin of %s", st[[1L]], st[[2L]], st[[2L]]))
  adapted <- surf_adapt_k(model, kk, caps, opts$adapt_k, function(kk) {
    surf_gam(formula_of(kk), d, family)
  }, labels)
  if (!identical(adapted$k, kk)) {
    model <- adapted$model
    kk <- adapted$k
    formula_text <- formula_of(kk)
  }
  final_checks <- NULL
  if (opts$residual_checks && !startsWith(family$family, "quasi")) {
    if (nrow(adapted$raised) > 0L) {
      again <- surf_residual_tests(model, observed, trials, opts$n_sim)
      checks_passed <- again$ok
      notes <- c(notes, "The residual checks were repeated on the model with the larger bases.")
      final_checks <- again[c("p_uniformity", "p_dispersion", "p_zero_inflation")]
    } else {
      final_checks <- as.list(selection[best, c("p_uniformity", "p_dispersion",
                                                "p_zero_inflation")])
    }
  }
  base$status <- "ok"
  base$reason <- paste(notes, collapse = " ")
  base$model <- model
  base$family <- name
  base$family_name <- model$family$family
  base$link <- model$family$link
  base$selection <- selection
  base$checks_passed <- checks_passed
  base$residual_checks <- if (is.null(final_checks)) NULL else unlist(final_checks)
  base$k_labels <- labels
  base$formula <- formula_text
  base$scale <- model$sig2
  base$k <- kk
  base$k_raised <- adapted$raised
  base$k_check <- adapted$check
  if (!is.null(base$k_check)) {
    base$k_check$smooth <- surf_term_labels(base$k_check$term, design, attr(d, "surfaces"))
    base$k_check$at_levels <- with(base$k_check, ifelse(
      type == "s1", kk$s1 >= caps$s1, ifelse(type == "s2", kk$s2 >= caps$s2,
                                             ifelse(type == "ti", kk$t1 >= caps$s1 &
                                                      kk$t2 >= caps$s2, NA))))
  }
  base$frame <- d
  base
}

# Responses simulated from a fitted model (observations x n_sim), with the
# fitted means (conditional on the random effects): the standard families by
# their definition, the extended families of mgcv (negative binomial,
# Tweedie) with their own random number generator; NULL for families that
# cannot be simulated (quasi-likelihood).
surf_simulate_responses <- function(model, n_sim, trials = NULL) {
  family <- model$family
  name <- family$family
  mu <- as.numeric(stats::fitted(model))
  n <- length(mu)
  w <- as.numeric(model$prior.weights)
  scale <- model$sig2
  draw <- if (identical(name, "gaussian")) {
    function() stats::rnorm(n, mu, sqrt(scale / w))
  } else if (identical(name, "Gamma")) {
    function() stats::rgamma(n, shape = 1 / scale, scale = mu * scale)
  } else if (identical(name, "poisson")) {
    function() stats::rpois(n, mu)
  } else if (identical(name, "binomial")) {
    size <- if (is.null(trials)) w else trials
    function() stats::rbinom(n, size, mu)
  } else if (is.function(family$rd)) {
    function() family$rd(mu, w, scale)
  } else {
    return(NULL)
  }
  matrix(as.numeric(replicate(n_sim, draw())), nrow = n)
}

# DHARMa tests of one fitted surface model, as residual_tests() does for
# fit_responses(): a test that cannot be computed gives NA (and the model is
# then not counted as passing).
surf_residual_tests <- function(model, observed, trials, n_sim) {
  out <- list(p_uniformity = NA_real_, p_dispersion = NA_real_,
              p_zero_inflation = NA_real_, n_passed = 0L, ok = NA, message = "")
  name <- model$family$family
  sims <- tryCatch(surf_simulate_responses(model, n_sim, trials), error = function(e) e)
  if (inherits(sims, "error")) {
    out$message <- paste("Residual simulation failed:", conditionMessage(sims))
    return(out)
  }
  if (is.null(sims)) {
    out$message <- sprintf("Residual checks are not available for the %s family.", name)
    return(out)
  }
  integer <- name %in% c("poisson", "binomial") || startsWith(name, "Negative Binomial")
  fitted <- as.numeric(stats::fitted(model))
  if (identical(name, "binomial") && !is.null(trials)) {
    fitted <- fitted * trials
  }
  sim <- tryCatch(
    DHARMa::createDHARMa(simulatedResponse = sims, observedResponse = observed,
                         fittedPredictedResponse = fitted, integerResponse = integer),
    error = function(e) e
  )
  if (inherits(sim, "error")) {
    out$message <- paste("Residual simulation failed:", conditionMessage(sim))
    return(out)
  }
  get_p <- function(test) {
    p <- tryCatch(as.numeric(test(sim, plot = FALSE)$p.value)[[1L]], error = function(e) NA_real_)
    if (length(p) == 0L) NA_real_ else p
  }
  out$p_uniformity <- get_p(DHARMa::testUniformity)
  out$p_dispersion <- get_p(DHARMa::testDispersion)
  out$p_zero_inflation <- get_p(DHARMa::testZeroInflation)
  p <- c(out$p_uniformity, out$p_dispersion, out$p_zero_inflation)
  out$n_passed <- sum(p >= 0.05, na.rm = TRUE)
  out$ok <- if (anyNA(p)) NA else all(p >= 0.05)
  out
}

# Readable names of the smooth terms of a surface model: the stressors for
# .s1 and .s2, and the group and time of each surface.
surf_term_labels <- function(terms, design, combos) {
  spec <- design$spec
  out <- gsub(".s1", spec$stressors[[1L]], terms, fixed = TRUE)
  out <- gsub(".s2", spec$stressors[[2L]], out, fixed = TRUE)
  out <- gsub(".unit", if (is.null(spec$unit)) "unit" else spec$unit, out, fixed = TRUE)
  has <- grepl(":\\.surfS[0-9]+$", out)
  if (any(has) && !is.null(combos)) {
    id <- sub("^.*:\\.surf", "", out[has])
    at <- match(id, combos$surface)
    where <- vapply(at, function(i) {
      if (is.na(i)) return("")
      parts <- c(if (nzchar(combos$context[[i]])) combos$context[[i]],
                 if (!is.na(combos$time[[i]])) paste(spec$time, combos$time[[i]]))
      paste(parts, collapse = ", ")
    }, character(1))
    base <- sub(":\\.surfS[0-9]+$", "", out[has])
    out[has] <- ifelse(nzchar(where), sprintf("%s [%s]", base, where), base)
  }
  out
}

# Rows of mgcv::k.check() with the smooth each one belongs to (`s1`, `s2`,
# `ti`, or `other` for random effects), and whether its basis seems too small:
# k-index below 1 with p < 0.05 and effective degrees of freedom above 80%
# of the basis dimension.
surf_k_table <- function(model) {
  check <- tryCatch(mgcv::k.check(model), error = function(e) NULL)
  if (is.null(check) || NROW(check) == 0L) {
    return(NULL)
  }
  term <- rownames(check)
  type <- ifelse(startsWith(term, "s(.s1"), "s1",
                 ifelse(startsWith(term, "s(.s2"), "s2",
                        ifelse(startsWith(term, "ti("), "ti", "other")))
  out <- data.frame(term = term, type = type, k = as.numeric(check[, "k'"]),
                    edf = as.numeric(check[, "edf"]),
                    k_index = as.numeric(check[, "k-index"]),
                    p_value = as.numeric(check[, "p-value"]), stringsAsFactors = FALSE)
  out$too_small <- out$type != "other" & is.finite(out$k_index) & out$k_index < 1 &
    is.finite(out$p_value) & out$p_value < 0.05 & is.finite(out$edf) & out$edf > 0.8 * out$k
  rownames(out) <- NULL
  out
}

# Doubles the basis of the smooths that seem too small (up to the number of
# levels) and refits, up to three times. Returns the model, the basis
# dimensions, what was raised and the final check.
surf_adapt_k <- function(model, kk, caps, adapt, refit, labels) {
  check <- surf_k_table(model)
  raised <- data.frame(smooth = character(), from = integer(), to = integer(),
                       stringsAsFactors = FALSE)
  if (!adapt) {
    return(list(model = model, k = kk, raised = raised, check = check))
  }
  limit <- list(s1 = caps$s1, s2 = caps$s2, t1 = caps$s1, t2 = caps$s2)
  for (round in 1:3) {
    if (is.null(check) || !any(check$too_small)) break
    low <- unique(check$type[check$too_small])
    new <- kk
    for (key in c(if ("s1" %in% low) "s1", if ("s2" %in% low) "s2",
                  if ("ti" %in% low) c("t1", "t2"))) {
      new[[key]] <- min(2L * kk[[key]], limit[[key]])
    }
    if (identical(new, kk)) break
    candidate <- refit(new)
    if (inherits(candidate, "error") || !isTRUE(candidate$converged)) break
    changed <- names(new)[unlist(new) != unlist(kk)]
    raised <- rbind(raised, data.frame(smooth = unname(labels[changed]),
                                       from = as.integer(unlist(kk[changed])),
                                       to = as.integer(unlist(new[changed])),
                                       stringsAsFactors = FALSE))
    model <- candidate
    kk <- new
    check <- surf_k_table(model)
  }
  list(model = model, k = kk, raised = raised, check = check)
}

surf_gam <- function(formula_text, d, family) {
  tryCatch(
    suppressWarnings(mgcv::gam(stats::as.formula(formula_text, env = baseenv()), data = d,
                               family = family, method = "REML")),
    error = function(e) e
  )
}

# Estimation -------------------------------------------------------------------------

# Surfaces of one response: for each `by` group, the grid and its control
# lines, the coefficient draws, and the quantities of each null model at
# each time (and their average over times).
surf_estimate_response <- function(fit, response, opts, sensitive) {
  f <- fit$fits[[response]]
  design <- fit$design
  if (!identical(f$status, "ok")) {
    return(list(grid = NULL, surfaces = surf_failed_rows(fit, response, opts, f$reason)))
  }
  model <- f$model
  family <- model$family$family
  proportion <- !is.null(f$trials) || family %in% c("binomial", "quasibinomial") ||
    startsWith(family, "Beta regression")
  frame <- f$frame
  combos <- attr(frame, "surfaces")
  # Draws of the coefficients from their approximate posterior, with the
  # covariance corrected for the uncertainty of the smoothing parameters; the
  # random effects are left out of the predictions.
  V <- tryCatch(stats::vcov(model, unconditional = TRUE), error = function(e) stats::vcov(model))
  B <- mgcv::rmvn(opts$n_sim, stats::coef(model), V)
  keep <- setdiff(seq_along(stats::coef(model)), surf_random_columns(model))
  cf <- list(keep = keep, beta = stats::coef(model)[keep], Bt = t(B[, keep, drop = FALSE]),
             exclude = surf_random_labels(model))
  grids <- list()
  rows <- list()
  for (ctx in unique(combos$context)) {
    here_combos <- combos[combos$context == ctx & !combos$before &
                            combos$surface %in% as.character(frame$.surf), , drop = FALSE]
    if (nrow(here_combos) == 0L) next
    here <- frame[frame$.context == ctx & frame$.surf != "(none)", , drop = FALSE]
    grid <- surf_grid(here, design$spec, opts)
    context_fun <- if (identical(opts$type, "local")) surf_context_local else surf_context
    out <- context_fun(model, cf, grid, here_combos, ctx, opts,
                       complement = sensitive && proportion,
                       additive_only = sensitive && !proportion, response, design,
                       here = here)
    grids[[length(grids) + 1L]] <- out$grid
    rows[[length(rows) + 1L]] <- out$surfaces
  }
  list(grid = bind_rows_base(grids), surfaces = bind_rows_base(rows))
}

surf_random_labels <- function(model) {
  labels <- vapply(model$smooth, function(s) s$label, character(1))
  random <- vapply(model$smooth, function(s) inherits(s, "random.effect"), logical(1))
  labels[random]
}

# Columns of the coefficients of the random effects (mgcv names them
# "<label>.<k>").
surf_random_columns <- function(model) {
  coefs <- names(stats::coef(model))
  labels <- surf_random_labels(model)
  which(Reduce(`|`, lapply(labels, function(l) startsWith(coefs, paste0(l, "."))),
               rep(FALSE, length(coefs))))
}

# Grid of a `by` group: n_grid levels of each stressor over its observed
# range (with the control, for the net deviations), the points too far from
# the observed combinations (and, for the net deviations, those whose control
# lines are), and the points on the control lines.
surf_grid <- function(here, spec, opts) {
  local <- identical(opts$type, "local")
  c1 <- as.numeric(spec$control[[1L]])
  c2 <- as.numeric(spec$control[[2L]])
  r1 <- range(c(here$.s1, if (!local) c1))
  r2 <- range(c(here$.s2, if (!local) c2))
  g1 <- seq(r1[[1L]], r1[[2L]], length.out = opts$n_grid)
  g2 <- seq(r2[[1L]], r2[[2L]], length.out = opts$n_grid)
  if (!local) {
    g1 <- sort(unique(c(g1, c1)))
    g2 <- sort(unique(c(g2, c2)))
  }
  pts <- unique(here[, c(".s1", ".s2")])
  dist <- opts$too_far
  if (is.null(dist)) {
    dist <- surf_default_distance(pts$.s1, pts$.s2, r1, r2, g1, g2)
  }
  far <- function(x, y) {
    surf_too_far(x, y, pts$.s1, pts$.s2, r1, r2, dist)
  }
  points <- expand.grid(i = seq_along(g1), j = seq_along(g2))
  points$x1 <- g1[points$i]
  points$x2 <- g2[points$j]
  inside <- !far(points$x1, points$x2)
  if (local) {
    points$inside <- inside
    points$control <- rep(FALSE, nrow(points))
  } else {
    edge1 <- !far(g1, rep(c2, length(g1)))
    edge2 <- !far(rep(c1, length(g2)), g2)
    points$inside <- inside & edge1[points$i] & edge2[points$j]
    points$control <- points$x1 == c1 | points$x2 == c2
  }
  list(g1 = g1, g2 = g2, c1 = c1, c2 = c2, r1 = r1, r2 = r2, points = points, too_far = dist)
}

# Default distance beyond which a point of the grid is too far from the
# observed combinations (px, py), with both gradients scaled to the unit
# interval: the largest distance from a point of the grid inside their convex
# hull to its nearest observed combination, so that nothing within the region
# that the design covers is left out (a complete grid of combinations, a Latin
# hypercube), and at least half the diagonal of the widest gaps between
# consecutive levels of each stressor (the same for a complete grid).
surf_default_distance <- function(px, py, r1, r2, g1, g2) {
  w1 <- if (diff(r1) > 0) diff(r1) else 1
  w2 <- if (diff(r2) > 0) diff(r2) else 1
  u <- (px - r1[[1L]]) / w1
  v <- (py - r2[[1L]]) / w2
  gap <- function(x) {
    s <- sort(unique(x))
    if (length(s) < 2L) 0 else max(diff(s))
  }
  dist <- 0.5 * sqrt(gap(u)^2 + gap(v)^2)
  hull <- if (length(u) >= 3L) grDevices::chull(u, v) else integer()
  if (length(hull) >= 3L) {
    q <- expand.grid(u = (g1 - r1[[1L]]) / w1, v = (g2 - r2[[1L]]) / w2)
    inside <- surf_in_hull(q$u, q$v, u[hull], v[hull])
    if (any(inside)) {
      dist <- max(dist, surf_nearest(q$u[inside], q$v[inside], u, v))
    }
  }
  dist * (1 + 1e-8)
}

# TRUE for the points (x, y) inside or on the convex polygon whose vertices
# (hx, hy) are listed clockwise, as grDevices::chull() gives them: the
# polygon lies on the right of each edge.
surf_in_hull <- function(x, y, hx, hy) {
  nxt <- c(seq_along(hx)[-1L], 1L)
  inside <- rep(TRUE, length(x))
  for (e in seq_along(hx)) {
    cross <- (hx[[nxt[[e]]]] - hx[[e]]) * (y - hy[[e]]) - (hy[[nxt[[e]]]] - hy[[e]]) * (x - hx[[e]])
    inside <- inside & cross <= 1e-9
  }
  inside
}

# Distance from each point (x, y) to the nearest of the points (px, py), on
# the same scale.
surf_nearest <- function(x, y, px, py) {
  out <- numeric(length(x))
  for (start in seq(1L, length(x), by = 2000L)) {
    at <- start:min(start + 1999L, length(x))
    d <- outer(x[at], px, "-")^2 + outer(y[at], py, "-")^2
    out[at] <- sqrt(apply(d, 1L, min))
  }
  out
}

# TRUE for the points (x, y) farther than `dist` from every observed point
# (px, py), with both gradients scaled to the unit interval over the ranges
# r1 and r2, as in mgcv::exclude.too.far().
surf_too_far <- function(x, y, px, py, r1, r2, dist) {
  w1 <- if (diff(r1) > 0) diff(r1) else 1
  w2 <- if (diff(r2) > 0) diff(r2) else 1
  surf_nearest((x - r1[[1L]]) / w1, (y - r2[[1L]]) / w2,
               (px - r1[[1L]]) / w1, (py - r2[[1L]]) / w2) > dist
}

# New data at the points (x1, x2) of a surface, for predictions without the
# random effects.
surf_newdata <- function(model, x1, x2, surface, level) {
  nd <- data.frame(.s1 = x1, .s2 = x2)
  mf <- model$model
  if (".level" %in% names(mf)) {
    nd$.level <- factor(level, levels = levels(mf$.level))
  }
  if (".surf" %in% names(mf)) {
    nd$.surf <- factor(surface, levels = levels(mf$.surf), ordered = is.ordered(mf$.surf))
  }
  for (v in setdiff(names(mf), names(nd))) {
    if (is.factor(mf[[v]])) {
      nd[[v]] <- factor(levels(mf[[v]])[[1L]], levels = levels(mf[[v]]))
    }
  }
  nd
}

# Linear predictor matrix and fitted means (on the response scale, or the
# complement for sensitive proportions) at the points (x1, x2) of a surface.
surf_lp <- function(model, cf, x1, x2, surface, level) {
  nd <- surf_newdata(model, x1, x2, surface, level)
  X <- stats::predict(model, nd, type = "lpmatrix", exclude = cf$exclude)[, cf$keep, drop = FALSE]
  list(X = X, eta = drop(X %*% cf$beta))
}

surf_draws <- function(model, cf, lp, complement, rows = NULL) {
  X <- if (is.null(rows)) lp$X else lp$X[rows, , drop = FALSE]
  eta <- if (is.null(rows)) lp$eta else lp$eta[rows]
  inv <- model$family$linkinv
  fitted <- inv(eta)
  draws <- matrix(inv(X %*% cf$Bt), nrow = nrow(X))
  if (complement) {
    fitted <- 1 - fitted
    draws <- 1 - draws
  }
  list(fitted = fitted, draws = draws)
}

# Effect of a level of one stressor alone (y) relative to the control (y0)
# under a null model: vectors or points x draws matrices of the same shape,
# as the single effects of estimate_interactions().
surf_effect <- function(nm, y0, y) {
  switch(nm,
         MU = log(pmax(y, 0)) - log(pmax(y0, 0)),
         BL = , SAM = y / y0 - 1,
         y - y0)
}

# Combined effect, interaction and relative deviation under a null model at
# a set of points, from the means of the control (y0), of each stressor alone
# (ya, yb) and of their combination (yab): vectors (the point estimates; y0
# may be one number) or points x draws matrices. The same values as the
# contrasts of estimate_interactions() for two stressors (checked in the
# tests), computed on whole matrices. `stress`: for the stress addition
# model, the sum of the general stresses of the two stressors alone, when
# already computed.
surf_quantities <- function(nm, y0, ya, yb, yab, shape, stress = NULL) {
  out <- switch(
    nm,
    AD = list(combined = yab - y0, interaction = yab - ya - yb + y0),
    MU = {
      l0 <- log(pmax(y0, 0))
      lab <- log(pmax(yab, 0))
      list(combined = lab - l0, interaction = lab - log(pmax(ya, 0)) - log(pmax(yb, 0)) + l0)
    },
    BL = list(combined = yab / y0 - 1, interaction = yab / y0 - (ya / y0) * (yb / y0)),
    SAM = {
      if (is.null(stress)) {
        stress <- sam_stress(ya / y0, shape) + sam_stress(yb / y0, shape)
      }
      list(combined = yab / y0 - 1, interaction = yab / y0 - sam_survival(stress, shape))
    },
    DO = list(interaction = pmin(yab, y0) - pmin(ya, yb))
  )
  out$relative <- switch(
    nm,
    MU = {
      p0 <- pmax(y0, 0)
      (pmax(yab, 0) - pmax(ya, 0) * pmax(yb, 0) / p0) / p0
    },
    BL = , SAM = out$interaction,
    out$interaction / y0
  )
  out
}

# Summary of the draws (points x draws) of a quantity at each point: standard
# error, pointwise interval (`intervals = TRUE`) and p-value, and the largest
# standardized deviation of each draw from the estimate over these points
# (for the simultaneous critical value). Non-finite draws are left out, and
# points with more than 5% of them are not estimable.
surf_stats <- function(estimate, draws, alpha, intervals = TRUE) {
  finite <- is.finite(draws)
  d <- draws
  if (all(finite)) {
    n <- rep(ncol(d), nrow(d))
    m <- rowMeans(d)
    se <- sqrt(rowSums((d - m)^2) / max(ncol(d) - 1, 1))
  } else {
    n <- rowSums(finite)
    d[!finite] <- NA
    m <- rowSums(d, na.rm = TRUE) / pmax(n, 1)
    se <- sqrt(rowSums((d - m)^2, na.rm = TRUE) / pmax(n - 1, 1))
  }
  usable <- n >= 0.95 * ncol(draws) & is.finite(estimate) & is.finite(se) & se > 0
  lower <- upper <- p <- rep(NA_real_, length(estimate))
  max_z <- rep(NA_real_, ncol(draws))
  if (any(usable)) {
    du <- d[usable, , drop = FALSE]
    if (intervals) {
      qs <- apply(du, 1L, stats::quantile, probs = c(alpha / 2, 1 - alpha / 2), na.rm = TRUE,
                  names = FALSE, type = 7)
      lower[usable] <- qs[1L, ]
      upper[usable] <- qs[2L, ]
    }
    nu <- n[usable]
    below <- rowSums(du <= 0, na.rm = TRUE) / nu
    above <- rowSums(du >= 0, na.rm = TRUE) / nu
    p[usable] <- pmin(1, pmax(2 * pmin(below, above), 1 / nu))
    z <- abs(du - estimate[usable]) / se[usable]
    z[is.na(z)] <- -Inf
    max_z <- apply(z, 2L, max)
    max_z[!is.finite(max_z)] <- NA_real_
  }
  list(estimate = estimate, se = se, usable = usable, lower = lower, upper = upper, p = p,
       max_z = max_z)
}

# Statistics of the chunks of points of a quantity, put together: vectors
# over all points, and the largest standardized deviation of each draw over
# all of them.
surf_join <- function(chunks) {
  out <- list()
  for (field in c("estimate", "se", "usable", "lower", "upper", "p")) {
    out[[field]] <- unlist(lapply(chunks, `[[`, field), use.names = FALSE)
  }
  out$max_z <- do.call(pmax, c(lapply(chunks, `[[`, "max_z"), list(na.rm = TRUE)))
  out
}

# Simultaneous critical value, band and p-values from the largest
# standardized deviation of each draw over the points (Ruppert et al. 2003).
surf_simultaneous <- function(st, level) {
  max_z <- st$max_z[is.finite(st$max_z)]
  t <- abs(st$estimate) / st$se
  ok <- st$usable
  critical <- if (length(max_z) > 0L) stats::quantile(max_z, level, names = FALSE) else NA_real_
  p <- rep(NA_real_, length(t))
  global <- NA_real_
  if (any(ok) && length(max_z) > 0L) {
    sorted <- sort(max_z)
    exceed <- length(sorted) - findInterval(t[ok], sorted, left.open = TRUE)
    p[ok] <- (exceed + 1) / (length(sorted) + 1)
    global <- (sum(sorted >= max(t[ok])) + 1) / (length(sorted) + 1)
  }
  list(critical = critical, p = p, global = global,
       lower = st$estimate - critical * st$se, upper = st$estimate + critical * st$se)
}

# Code of an effect from its simultaneous p-value: "0", "+" or "-".
surf_codes <- function(st, sim, alpha) {
  ifelse(!st$usable, NA_character_,
         ifelse(sim$p >= alpha, "0", ifelse(st$estimate > 0, "+", "-")))
}

# Element-wise sum and product by a number of lists of quantities (each a
# list with `estimate` and `draws`), for the average over times.
surf_add <- function(a, b) {
  if (!is.null(a$estimate)) {
    return(list(estimate = a$estimate + b$estimate, draws = a$draws + b$draws))
  }
  stats::setNames(lapply(names(a), function(k) surf_add(a[[k]], b[[k]])), names(a))
}

surf_scale <- function(a, factor) {
  if (!is.null(a$estimate)) {
    return(list(estimate = a$estimate * factor, draws = a$draws * factor))
  }
  stats::setNames(lapply(names(a), function(k) surf_scale(a[[k]], factor)), names(a))
}

# All surfaces of one `by` group: every time (and the average over times),
# every null model. The grid points are processed in chunks, so that the
# draws of each chunk (points x draws) fit in memory.
surf_context <- function(model, cf, grid, here_combos, ctx, opts, complement, additive_only,
                         response, design, here = NULL) {
  spec <- design$spec
  pts <- grid$points
  est_rows <- which(pts$inside & !pts$control)
  i1 <- pts$i[est_rows]
  j2 <- pts$j[est_rows]
  n_sim <- ncol(cf$Bt)
  surfaces <- here_combos$surface
  K <- length(surfaces)
  labels <- c(here_combos$time, if (opts$overall && K >= 2L) "overall")
  n_labels <- length(labels)
  averaged <- n_labels > K
  models <- opts$null_models
  used <- models[!additive_only | models == "AD"]
  # Means at the control and along the control lines, and the linear
  # predictor matrix of the grid points, at each time.
  lines <- lapply(seq_len(K), function(k) {
    lp <- function(x1, x2) {
      surf_lp(model, cf, x1, x2, surfaces[[k]], here_combos$level[[k]])
    }
    list(a = surf_draws(model, cf, lp(grid$g1, rep(grid$c2, length(grid$g1))), complement),
         b = surf_draws(model, cf, lp(rep(grid$c1, length(grid$g2)), grid$g2), complement),
         c = surf_draws(model, cf, lp(grid$c1, grid$c2), complement),
         ab = if (length(est_rows) > 0L) lp(pts$x1[est_rows], pts$x2[est_rows]) else NULL)
  })
  # General stress of each level of each stressor alone, for the stress
  # addition model.
  if ("SAM" %in% used) {
    for (k in seq_len(K)) {
      lines[[k]]$stress <- lapply(lines[[k]][c("a", "b")], function(line) {
        n <- length(line$fitted)
        c0 <- lines[[k]]$c
        list(fitted = sam_stress(line$fitted / c0$fitted, opts$sam_shape),
             draws = matrix(sam_stress(line$draws / matrix(c0$draws, nrow = n, ncol = n_sim,
                                                           byrow = TRUE), opts$sam_shape),
                            nrow = n))
      })
    }
  }
  # Single effects along the control lines (the dominance model has none).
  singles <- list()
  for (nm in setdiff(used, "DO")) {
    per_time <- lapply(lines, function(l) {
      list(a = surf_line_effect(nm, l$c, l$a), b = surf_line_effect(nm, l$c, l$b))
    })
    if (averaged) {
      per_time[[n_labels]] <- surf_scale(Reduce(surf_add, per_time), 1 / K)
    }
    singles[[nm]] <- per_time
  }
  # Combined effects, interactions and relative deviations, chunk by chunk.
  stats <- stats::setNames(lapply(used, function(nm) vector("list", n_labels)), used)
  chunk_size <- max(10L, floor(4e5 / n_sim))
  chunks <- if (length(est_rows) > 0L) {
    split(seq_along(est_rows), ceiling(seq_along(est_rows) / chunk_size))
  } else {
    list()
  }
  keep <- function(nm, q) {
    list(interaction = surf_stats(q$interaction$estimate, q$interaction$draws, opts$alpha),
         combined = if (is.null(q$combined)) NULL else {
           surf_stats(q$combined$estimate, q$combined$draws, opts$alpha, intervals = FALSE)
         },
         relative = if (is.null(opts$margin)) {
           list(estimate = q$relative$estimate)
         } else {
           surf_stats(q$relative$estimate, q$relative$draws, opts$alpha, intervals = FALSE)
         })
  }
  # Points outside the domain of SAM at each time (and, for the average, at
  # some time): a stressor alone raises the response there.
  sam_off <- lapply(seq_len(n_labels), function(k) logical())
  for (chunk in chunks) {
    n_chunk <- length(chunk)
    sums <- list()
    sam_any <- rep(FALSE, n_chunk)
    for (k in seq_len(K)) {
      l <- lines[[k]]
      ab <- surf_draws(model, cf, l$ab, complement, rows = chunk)
      y0 <- matrix(l$c$draws, nrow = n_chunk, ncol = n_sim, byrow = TRUE)
      ya <- l$a$draws[i1[chunk], , drop = FALSE]
      yb <- l$b$draws[j2[chunk], , drop = FALSE]
      for (nm in used) {
        stress <- if (identical(nm, "SAM")) {
          list(fitted = l$stress$a$fitted[i1[chunk]] + l$stress$b$fitted[j2[chunk]],
               draws = l$stress$a$draws[i1[chunk], , drop = FALSE] +
                 l$stress$b$draws[j2[chunk], , drop = FALSE])
        }
        e <- surf_quantities(nm, l$c$fitted, l$a$fitted[i1[chunk]], l$b$fitted[j2[chunk]],
                             ab$fitted, opts$sam_shape, stress$fitted)
        d <- surf_quantities(nm, y0, ya, yb, ab$draws, opts$sam_shape, stress$draws)
        if (identical(nm, "SAM")) {
          off <- l$a$fitted[i1[chunk]] > l$c$fitted | l$b$fitted[j2[chunk]] > l$c$fitted
          for (key in names(e)) {
            e[[key]][off] <- NaN
            d[[key]][off, ] <- NaN
          }
          sam_off[[k]] <- c(sam_off[[k]], off)
          sam_any <- sam_any | off
        }
        q <- stats::setNames(lapply(names(e), function(key) {
          list(estimate = e[[key]], draws = d[[key]])
        }), names(e))
        stats[[nm]][[k]] <- c(stats[[nm]][[k]], list(keep(nm, q)))
        if (averaged) {
          sums[[nm]] <- if (k == 1L) q else surf_add(sums[[nm]], q)
        }
      }
    }
    if (averaged) {
      for (nm in used) {
        stats[[nm]][[n_labels]] <- c(stats[[nm]][[n_labels]],
                                     list(keep(nm, surf_scale(sums[[nm]], 1 / K))))
      }
      sam_off[[n_labels]] <- c(sam_off[[n_labels]], sam_any)
    }
  }
  grid_rows <- list()
  surface_rows <- list()
  for (nm in models) {
    for (k in seq_len(n_labels)) {
      st <- NULL
      if (nm %in% used && length(chunks) > 0L) {
        parts <- stats[[nm]][[k]]
        st <- list(interaction = surf_join(lapply(parts, `[[`, "interaction")),
                   combined = if (identical(nm, "DO")) NULL else {
                     surf_join(lapply(parts, `[[`, "combined"))
                   },
                   relative = if (is.null(opts$margin)) {
                     list(estimate = unlist(lapply(parts, function(x) x$relative$estimate)))
                   } else {
                     surf_join(lapply(parts, `[[`, "relative"))
                   })
      }
      out <- surf_assemble(st, if (nm %in% names(singles)) singles[[nm]][[k]] else NULL, nm,
                           pts, est_rows, opts, applicable = nm %in% used,
                           off_domain = if (identical(nm, "SAM") && nm %in% used &&
                                              length(sam_off[[k]]) == length(est_rows)) {
                             sam_off[[k]]
                           })
      label <- labels[[k]]
      g <- cbind(data.frame(response = response, context = ctx, stringsAsFactors = FALSE),
                 surf_by_columns(design, ctx, nrow(out$grid)),
                 data.frame(time = label, stringsAsFactors = FALSE),
                 out$grid)
      names(g)[names(g) == ".x1"] <- spec$stressors[[1L]]
      names(g)[names(g) == ".x2"] <- spec$stressors[[2L]]
      grid_rows[[length(grid_rows) + 1L]] <- g
      sm <- cbind(data.frame(response = response, context = ctx, stringsAsFactors = FALSE),
                  surf_by_columns(design, ctx, 1L),
                  data.frame(time = label, null_model = nm, stringsAsFactors = FALSE),
                  out$summary)
      names(sm)[names(sm) == "max_x1"] <- paste0("max_", spec$stressors[[1L]])
      names(sm)[names(sm) == "max_x2"] <- paste0("max_", spec$stressors[[2L]])
      surface_rows[[length(surface_rows) + 1L]] <- sm
    }
  }
  list(grid = bind_rows_base(grid_rows), surfaces = bind_rows_base(surface_rows))
}

# Local interactions (Madge Pimentel et al. 2025) -------------------------------
#
# At a point (x1, x2), with the point itself as the control and a small step
# of each stressor as its stress, the interaction of the four means divided
# by the product of the steps tends, as the steps shrink, to the cross
# derivative of the surface on the scale of the null model: the response for
# AD, its logarithm for MU. It is approximated here by central differences
# with steps of 0.1% of the observed range of each stressor, and the slopes of
# each stressor (the local single effects) from the same four points.

# All local interactions of one `by` group: at every point of the grid, at
# every time (and their average over times), under every null model; and
# their average over the observations.
surf_context_local <- function(model, cf, grid, here_combos, ctx, opts, complement,
                               additive_only, response, design, here) {
  spec <- design$spec
  pts <- grid$points
  est_rows <- which(pts$inside)
  n_sim <- ncol(cf$Bt)
  surfaces <- here_combos$surface
  K <- length(surfaces)
  labels <- c(here_combos$time, if (opts$overall && K >= 2L) "overall")
  n_labels <- length(labels)
  averaged <- n_labels > K
  models <- opts$null_models
  used <- models[!additive_only | models == "AD"]
  family <- model$family
  h <- 5e-4 * c(diff(grid$r1), diff(grid$r2))
  # Linear predictor matrices at the four corners of the stencil of each
  # point, whose centre stays within the observed ranges.
  stencil <- function(x1, x2, k) {
    a <- pmin(pmax(x1, grid$r1[[1L]] + h[[1L]]), grid$r1[[2L]] - h[[1L]])
    b <- pmin(pmax(x2, grid$r2[[1L]] + h[[2L]]), grid$r2[[2L]] - h[[2L]])
    lp <- function(x, y) surf_lp(model, cf, x, y, surfaces[[k]], here_combos$level[[k]])
    list(pp = lp(a + h[[1L]], b + h[[2L]]), pm = lp(a + h[[1L]], b - h[[2L]]),
         mp = lp(a - h[[1L]], b + h[[2L]]), mm = lp(a - h[[1L]], b - h[[2L]]))
  }
  # Fitted values and draws of the cross derivative and the slopes at the rows
  # `rows` of a stencil, under each null model.
  quantities <- function(st, rows = NULL) {
    eta <- lapply(st, function(l) if (is.null(rows)) l$eta else l$eta[rows])
    draws <- lapply(st, function(l) {
      X <- if (is.null(rows)) l$X else l$X[rows, , drop = FALSE]
      X %*% cf$Bt
    })
    out <- list()
    for (nm in used) {
      fv <- lapply(eta, function(e) surf_local_scale(nm, e, family, complement))
      dv <- lapply(draws, function(e) surf_local_scale(nm, e, family, complement))
      e <- surf_local_differences(fv, h)
      d <- surf_local_differences(dv, h)
      out[[nm]] <- stats::setNames(lapply(names(e), function(key) {
        list(estimate = e[[key]], draws = d[[key]])
      }), names(e))
    }
    out
  }
  per_time <- lapply(seq_len(K), function(k) {
    obs <- here[here$.surf == surfaces[[k]], c(".s1", ".s2"), drop = FALSE]
    key <- paste_key(sprintf("%.17g", obs$.s1), sprintf("%.17g", obs$.s2))
    first <- !duplicated(key)
    list(grid = if (length(est_rows) > 0L) {
           stencil(pts$x1[est_rows], pts$x2[est_rows], k)
         },
         observed = stencil(obs$.s1[first], obs$.s2[first], k),
         weight = as.numeric(table(factor(key, levels = key[first]))),
         n = nrow(obs))
  })
  # Average over the observations of each time (weighted by the number of
  # observations at each combination), and over the times.
  average <- stats::setNames(lapply(used, function(nm) vector("list", n_labels)), used)
  for (k in seq_len(K)) {
    pt <- per_time[[k]]
    q <- quantities(pt$observed)
    w <- pt$weight / sum(pt$weight)
    for (nm in used) {
      inter <- q[[nm]]$interaction
      average[[nm]][[k]] <- list(estimate = sum(w * inter$estimate),
                                 draws = colSums(w * inter$draws), n = pt$n)
    }
  }
  if (averaged) {
    for (nm in used) {
      parts <- average[[nm]][seq_len(K)]
      average[[nm]][[n_labels]] <- list(
        estimate = mean(vapply(parts, `[[`, numeric(1), "estimate")),
        draws = Reduce(`+`, lapply(parts, `[[`, "draws")) / K,
        n = sum(vapply(parts, `[[`, numeric(1), "n"))
      )
    }
  }
  # Cross derivatives and slopes over the grid, chunk by chunk.
  stats <- stats::setNames(lapply(used, function(nm) vector("list", n_labels)), used)
  chunk_size <- max(10L, floor(2e5 / n_sim))
  chunks <- if (length(est_rows) > 0L) {
    split(seq_along(est_rows), ceiling(seq_along(est_rows) / chunk_size))
  } else {
    list()
  }
  keep <- function(q) {
    list(interaction = surf_stats(q$interaction$estimate, q$interaction$draws, opts$alpha),
         slope_a = surf_stats(q$slope_a$estimate, q$slope_a$draws, opts$alpha,
                              intervals = FALSE),
         slope_b = surf_stats(q$slope_b$estimate, q$slope_b$draws, opts$alpha,
                              intervals = FALSE))
  }
  for (chunk in chunks) {
    sums <- list()
    for (k in seq_len(K)) {
      q <- quantities(per_time[[k]]$grid, rows = chunk)
      for (nm in used) {
        stats[[nm]][[k]] <- c(stats[[nm]][[k]], list(keep(q[[nm]])))
        if (averaged) {
          sums[[nm]] <- if (k == 1L) q[[nm]] else surf_add(sums[[nm]], q[[nm]])
        }
      }
    }
    if (averaged) {
      for (nm in used) {
        stats[[nm]][[n_labels]] <- c(stats[[nm]][[n_labels]],
                                     list(keep(surf_scale(sums[[nm]], 1 / K))))
      }
    }
  }
  grid_rows <- list()
  surface_rows <- list()
  for (nm in models) {
    for (k in seq_len(n_labels)) {
      st <- NULL
      if (nm %in% used && length(chunks) > 0L) {
        parts <- stats[[nm]][[k]]
        st <- stats::setNames(lapply(c("interaction", "slope_a", "slope_b"), function(key) {
          surf_join(lapply(parts, `[[`, key))
        }), c("interaction", "slope_a", "slope_b"))
      }
      out <- surf_assemble_local(st, if (nm %in% used) average[[nm]][[k]] else NULL, nm,
                                 pts, est_rows, opts, applicable = nm %in% used)
      label <- labels[[k]]
      g <- cbind(data.frame(response = response, context = ctx, stringsAsFactors = FALSE),
                 surf_by_columns(design, ctx, nrow(out$grid)),
                 data.frame(time = label, stringsAsFactors = FALSE),
                 out$grid)
      names(g)[names(g) == ".x1"] <- spec$stressors[[1L]]
      names(g)[names(g) == ".x2"] <- spec$stressors[[2L]]
      grid_rows[[length(grid_rows) + 1L]] <- g
      sm <- cbind(data.frame(response = response, context = ctx, stringsAsFactors = FALSE),
                  surf_by_columns(design, ctx, 1L),
                  data.frame(time = label, null_model = nm, stringsAsFactors = FALSE),
                  out$summary)
      names(sm)[names(sm) == "max_x1"] <- paste0("max_", spec$stressors[[1L]])
      names(sm)[names(sm) == "max_x2"] <- paste0("max_", spec$stressors[[2L]])
      surface_rows[[length(surface_rows) + 1L]] <- sm
    }
  }
  list(grid = bind_rows_base(grid_rows), surfaces = bind_rows_base(surface_rows))
}

# Values of a surface on the scale of a null model, from its linear predictor
# (vector or points x draws matrix): the mean (AD) or its logarithm (MU), of
# the complement of a proportion when an increase means sensitivity. Computed
# from the linear predictor where the link allows it, so that proportions near
# 0 or 1 and their logarithms keep their precision; logarithms of means that
# are not positive are NaN.
surf_local_scale <- function(nm, eta, family, complement) {
  link <- family$link
  sign <- if (complement) -1 else 1
  out <- if (identical(nm, "MU")) {
    switch(link,
           log = if (!complement) eta,
           logit = stats::plogis(sign * eta, log.p = TRUE),
           probit = stats::pnorm(sign * eta, log.p = TRUE),
           cloglog = if (complement) -exp(eta) else log(-expm1(-exp(eta))),
           NULL)
  } else {
    switch(link,
           logit = stats::plogis(sign * eta),
           probit = stats::pnorm(sign * eta),
           cloglog = if (complement) exp(-exp(eta)) else -expm1(-exp(eta)),
           NULL)
  }
  if (is.null(out)) {
    mu <- family$linkinv(eta)
    if (complement) mu <- 1 - mu
    if (identical(nm, "MU")) {
      out <- rep(NaN, length(mu))
      positive <- is.finite(mu) & mu > 0
      out[positive] <- log(mu[positive])
    } else {
      out <- mu
    }
  }
  if (is.matrix(eta)) {
    out <- matrix(out, nrow = nrow(eta), ncol = ncol(eta))
  } else {
    out <- as.vector(out)
  }
  out
}

# Cross derivative and slopes by central differences, from the values at the
# corners of the stencil (pp: both stressors up, pm: the first up and the
# second down, ...) and the half steps h.
surf_local_differences <- function(v, h) {
  list(interaction = (v$pp - v$pm - v$mp + v$mm) / (4 * h[[1L]] * h[[2L]]),
       slope_a = (v$pp + v$pm - v$mp - v$mm) / (4 * h[[1L]]),
       slope_b = (v$pp - v$pm + v$mp - v$mm) / (4 * h[[2L]]))
}

# Rows of the grid and the summary of one surface and null model for the
# local interactions: estimates, simultaneous bands, slopes, codes and
# classes, and the average interaction over the observations.
surf_assemble_local <- function(st, average, nm, pts, est_rows, opts, applicable) {
  n <- nrow(pts)
  g <- data.frame(.x1 = pts$x1, .x2 = pts$x2, null_model = nm,
                  scale = null_model_scale(nm), status = "outside", stringsAsFactors = FALSE)
  na <- rep(NA_real_, n)
  for (col in c("estimate", "se", "lower", "upper", "lower_pointwise", "upper_pointwise",
                "p_value", "p_simultaneous", "slope_a", "slope_b")) {
    g[[col]] <- na
  }
  for (col in c("code_a", "code_b", "code_interaction", "class")) {
    g[[col]] <- NA_character_
  }
  summary <- data.frame(n_points = 0L, critical = NA_real_, p_global = NA_real_,
                        detected = NA_real_, detected_positive = NA_real_,
                        detected_negative = NA_real_, share_AD = NA_real_,
                        share_plusS = NA_real_, share_minusS = NA_real_,
                        share_plusA = NA_real_, share_minusA = NA_real_,
                        average = NA_real_, average_se = NA_real_, average_lower = NA_real_,
                        average_upper = NA_real_, average_p_value = NA_real_,
                        n_observations = 0L, max_estimate = NA_real_, max_x1 = NA_real_,
                        max_x2 = NA_real_, status = "ok", reason = "",
                        stringsAsFactors = FALSE)
  if (!applicable) {
    g$status[pts$inside] <- "not_applicable"
    summary$status <- "not_applicable"
    summary$reason <- paste(
      "An increase in this response means sensitivity: only the simple addition model",
      "applies to responses that are not proportions."
    )
    return(list(grid = g, summary = summary))
  }
  if (!is.null(average)) {
    a <- surf_stats(average$estimate, matrix(average$draws, nrow = 1L), opts$alpha)
    if (isTRUE(a$usable)) {
      summary$average <- a$estimate
      summary$average_se <- a$se
      summary$average_lower <- a$lower
      summary$average_upper <- a$upper
      summary$average_p_value <- a$p
    }
    summary$n_observations <- as.integer(average$n)
  }
  if (length(est_rows) == 0L || is.null(st)) {
    summary$status <- "not_estimable"
    summary$reason <- "No point of the grid lies near the observed levels."
    return(list(grid = g, summary = summary))
  }
  level <- 1 - opts$alpha
  inter <- st$interaction
  sim <- surf_simultaneous(inter, level)
  rows <- est_rows
  usable <- inter$usable
  g$status[rows] <- ifelse(usable, "ok", "not_estimable")
  g$estimate[rows] <- inter$estimate
  g$se[rows] <- ifelse(usable, inter$se, NA_real_)
  g$lower[rows] <- ifelse(usable, sim$lower, NA_real_)
  g$upper[rows] <- ifelse(usable, sim$upper, NA_real_)
  g$lower_pointwise[rows] <- inter$lower
  g$upper_pointwise[rows] <- inter$upper
  g$p_value[rows] <- inter$p
  g$p_simultaneous[rows] <- sim$p
  code_i <- surf_codes(inter, sim, opts$alpha)
  slope_codes <- lapply(c("slope_a", "slope_b"), function(key) {
    ss <- st[[key]]
    surf_codes(ss, surf_simultaneous(ss, level), opts$alpha)
  })
  g$slope_a[rows] <- st$slope_a$estimate
  g$slope_b[rows] <- st$slope_b$estimate
  g$code_a[rows] <- slope_codes[[1L]]
  g$code_b[rows] <- slope_codes[[2L]]
  g$code_interaction[rows] <- code_i
  g$class[rows] <- vapply(seq_along(rows), function(r) {
    piggott_class(c(slope_codes[[1L]][[r]], slope_codes[[2L]][[r]]), code_i[[r]])
  }, character(1))
  detected <- usable & code_i %in% c("+", "-")
  share <- function(x) if (any(usable)) mean(x[usable] %in% TRUE) else NA_real_
  summary$n_points <- sum(usable)
  summary$critical <- sim$critical
  summary$p_global <- sim$global
  summary$detected <- share(detected)
  summary$detected_positive <- share(detected & inter$estimate > 0)
  summary$detected_negative <- share(detected & inter$estimate < 0)
  classes <- g$class[rows]
  summary$share_AD <- share(classes == "AD")
  summary$share_plusS <- share(classes == "+S")
  summary$share_minusS <- share(classes == "-S")
  summary$share_plusA <- share(classes == "+A")
  summary$share_minusA <- share(classes == "-A")
  if (any(usable)) {
    top <- rows[usable][which.max(abs(inter$estimate[usable]))]
    summary$max_estimate <- g$estimate[[top]]
    summary$max_x1 <- g$.x1[[top]]
    summary$max_x2 <- g$.x2[[top]]
  } else {
    summary$status <- "not_estimable"
    summary$reason <- "The interaction could not be estimated at any point of the grid."
  }
  list(grid = g, summary = summary)
}

# Single effect of each level along a control line (points x draws).
surf_line_effect <- function(nm, control, line) {
  n <- length(line$fitted)
  list(estimate = surf_effect(nm, control$fitted, line$fitted),
       draws = surf_effect(nm, matrix(control$draws, nrow = n, ncol = length(control$draws),
                                      byrow = TRUE), line$draws))
}

surf_by_columns <- function(design, ctx, n) {
  spec <- design$spec
  out <- data.frame(row.names = seq_len(n))
  if (length(spec$by) > 0L) {
    row <- design$cells[design$cells$context == ctx, spec$by, drop = FALSE][1L, , drop = FALSE]
    for (b in spec$by) {
      out[[b]] <- rep(as.character(row[[b]]), n)
    }
  }
  out
}

# Rows of the grid and the summary of one surface and null model: estimates,
# simultaneous bands, codes, classes and verdicts.
surf_assemble <- function(st, singles, nm, pts, est_rows, opts, applicable,
                          off_domain = NULL) {
  n <- nrow(pts)
  g <- data.frame(.x1 = pts$x1, .x2 = pts$x2, null_model = nm,
                  scale = null_model_scale(nm), status = "outside", stringsAsFactors = FALSE)
  g$status[pts$inside & pts$control] <- "control"
  na <- rep(NA_real_, n)
  for (col in c("estimate", "se", "lower", "upper", "lower_pointwise", "upper_pointwise",
                "p_value", "p_simultaneous", "relative", "single_a", "single_b", "combined")) {
    g[[col]] <- na
  }
  g$estimate[g$status == "control"] <- 0
  for (col in c("code_a", "code_b", "code_combined", "code_interaction", "class")) {
    g[[col]] <- NA_character_
  }
  if (!is.null(opts$margin)) {
    g$verdict <- NA_character_
  }
  summary <- data.frame(n_points = 0L, critical = NA_real_, p_global = NA_real_,
                        detected = NA_real_, detected_positive = NA_real_,
                        detected_negative = NA_real_, share_AD = NA_real_,
                        share_plusS = NA_real_, share_minusS = NA_real_,
                        share_plusA = NA_real_, share_minusA = NA_real_,
                        stringsAsFactors = FALSE)
  if (!is.null(opts$margin)) {
    summary$share_deviation <- NA_real_
    summary$share_negligible <- NA_real_
    summary$share_equivalent <- NA_real_
    summary$share_inconclusive <- NA_real_
  }
  summary$max_estimate <- NA_real_
  summary$max_x1 <- NA_real_
  summary$max_x2 <- NA_real_
  summary$status <- "ok"
  summary$reason <- ""
  if (!applicable) {
    g$status[g$status != "outside"] <- "not_applicable"
    g$estimate <- na
    summary$status <- "not_applicable"
    summary$reason <- paste(
      "An increase in this response means sensitivity: only the simple addition model",
      "applies to responses that are not proportions."
    )
    return(list(grid = g, summary = summary))
  }
  if (length(est_rows) == 0L || is.null(st)) {
    summary$status <- "not_estimable"
    summary$reason <- paste("No point of the grid lies near the observed levels and their",
                            "control lines.")
    return(list(grid = g, summary = summary))
  }
  level <- 1 - opts$alpha
  inter <- st$interaction
  sim <- surf_simultaneous(inter, level)
  rows <- est_rows
  usable <- inter$usable
  g$status[rows] <- ifelse(usable, "ok", "not_estimable")
  g$estimate[rows] <- inter$estimate
  g$se[rows] <- ifelse(usable, inter$se, NA_real_)
  g$lower[rows] <- ifelse(usable, sim$lower, NA_real_)
  g$upper[rows] <- ifelse(usable, sim$upper, NA_real_)
  g$lower_pointwise[rows] <- inter$lower
  g$upper_pointwise[rows] <- inter$upper
  g$p_value[rows] <- inter$p
  g$p_simultaneous[rows] <- sim$p
  g$relative[rows] <- st$relative$estimate
  code_i <- surf_codes(inter, sim, opts$alpha)
  g$code_interaction[rows] <- code_i
  detected <- usable & code_i %in% c("+", "-")
  if (!is.null(singles) && !is.null(st$combined)) {
    # Single effects, tested over the levels of their stressor that the
    # estimated points use.
    index <- list(a = pts$i[rows], b = pts$j[rows])
    single <- lapply(c("a", "b"), function(s) {
      at <- sort(unique(index[[s]]))
      q <- singles[[s]]
      ss <- surf_stats(q$estimate[at], q$draws[at, , drop = FALSE], opts$alpha, intervals = FALSE)
      code <- surf_codes(ss, surf_simultaneous(ss, level), opts$alpha)
      pos <- match(index[[s]], at)
      list(estimate = ss$estimate[pos], code = code[pos])
    })
    comb <- st$combined
    code_c <- surf_codes(comb, surf_simultaneous(comb, level), opts$alpha)
    g$single_a[rows] <- single[[1L]]$estimate
    g$single_b[rows] <- single[[2L]]$estimate
    g$combined[rows] <- comb$estimate
    g$code_a[rows] <- single[[1L]]$code
    g$code_b[rows] <- single[[2L]]$code
    g$code_combined[rows] <- code_c
    strong <- vapply(seq_along(rows), function(r) {
      strong_interaction_code(code_i[[r]], c(single[[1L]]$estimate[[r]],
                                             single[[2L]]$estimate[[r]]),
                              comb$estimate[[r]], inter$estimate[[r]])
    }, character(1))
    g$code_interaction[rows] <- strong
    g$class[rows] <- vapply(seq_along(rows), function(r) {
      piggott_class(c(single[[1L]]$code[[r]], single[[2L]]$code[[r]]), strong[[r]])
    }, character(1))
  }
  if (!is.null(opts$margin)) {
    rel <- st$relative
    rel_sim <- surf_simultaneous(rel, 1 - 2 * opts$alpha)
    equivalent <- rel$usable & rel_sim$lower > -opts$margin & rel_sim$upper < opts$margin
    verdict <- ifelse(detected & equivalent, "negligible",
                      ifelse(detected, "deviation",
                             ifelse(equivalent, "equivalent", "inconclusive")))
    verdict[!usable] <- NA_character_
    g$verdict[rows] <- verdict
  }
  share <- function(x) if (any(usable)) mean(x[usable] %in% TRUE) else NA_real_
  summary$n_points <- sum(usable)
  summary$critical <- sim$critical
  summary$p_global <- sim$global
  summary$detected <- share(detected)
  summary$detected_positive <- share(detected & inter$estimate > 0)
  summary$detected_negative <- share(detected & inter$estimate < 0)
  if (!identical(nm, "DO")) {
    classes <- g$class[rows]
    summary$share_AD <- share(classes == "AD")
    summary$share_plusS <- share(classes == "+S")
    summary$share_minusS <- share(classes == "-S")
    summary$share_plusA <- share(classes == "+A")
    summary$share_minusA <- share(classes == "-A")
  }
  if (!is.null(opts$margin)) {
    v <- g$verdict[rows]
    summary$share_deviation <- share(v == "deviation")
    summary$share_negligible <- share(v == "negligible")
    summary$share_equivalent <- share(v == "equivalent")
    summary$share_inconclusive <- share(v == "inconclusive")
  }
  if (any(usable)) {
    top <- rows[usable][which.max(abs(inter$estimate[usable]))]
    summary$max_estimate <- g$estimate[[top]]
    summary$max_x1 <- g$.x1[[top]]
    summary$max_x2 <- g$.x2[[top]]
  } else {
    summary$status <- "not_estimable"
    summary$reason <- "The interaction could not be estimated at any point of the grid."
  }
  if (!is.null(off_domain) && any(off_domain)) {
    # Points outside the domain of the null model (SAM: a stressor alone
    # raises the response there), as relative_assumption() decides for
    # factorial designs, from the point estimates.
    out <- rows[off_domain]
    g$status[out] <- "not_applicable"
    g$estimate[out] <- NA_real_
    g$relative[out] <- NA_real_
    g$class[out] <- NA_character_
    g$code_interaction[out] <- NA_character_
    why <- paste("The stress addition model needs stressors that reduce the response",
                 "(Liess et al. 2016)")
    if (all(off_domain)) {
      summary$status <- "not_applicable"
      summary$reason <- paste0(why, ": a stressor alone raises it at every point of the grid.")
    } else {
      summary$reason <- trimws(paste(summary$reason, sprintf(
        "%s: not applicable at %d of %d points, where a stressor alone raises it.", why,
        sum(off_domain), length(off_domain)
      )))
    }
  }
  list(grid = g, summary = summary)
}

surf_failed_rows <- function(fit, response, opts, reason) {
  design <- fit$design
  rows <- lapply(unique(design$cells$context), function(ctx) {
    cbind(data.frame(response = response, context = ctx, stringsAsFactors = FALSE),
          surf_by_columns(design, ctx, length(opts$null_models)),
          data.frame(time = NA_character_, null_model = opts$null_models, n_points = 0L,
                     status = "not_estimable", reason = paste("The model failed:", reason),
                     stringsAsFactors = FALSE))
  })
  bind_rows_base(rows)
}

# Methods -------------------------------------------------------------------------

#' @export
print.must_surface_fit <- function(x, ...) {
  spec <- x$design$spec
  st <- x$settings
  cat(sprintf("<must_surface_fit> %d response%s; surfaces over %s and %s\n", length(x$fits),
              if (length(x$fits) == 1L) "" else "s", spec$stressors[[1L]], spec$stressors[[2L]]))
  cat(sprintf("Interaction smooth penalized towards %s (`interaction = \"%s\"`)\n",
              if (identical(st$interaction, "smooth")) {
                "a product of linear trends"
              } else {
                "no interaction"
              }, st$interaction))
  cat(sprintf("Residual checks: %s; bases %s; seed: %s\n",
              if (isTRUE(st$residual_checks)) {
                sprintf("DHARMa (%d simulations)", st$n_sim_residuals)
              } else {
                "not run"
              },
              if (isTRUE(st$adapt_k)) "enlarged when too small" else "as given",
              format(st$seed)))
  for (f in x$fits) {
    if (!identical(f$status, "ok")) {
      cat(sprintf("  %s: failed (%s)\n", f$response, f$reason))
      next
    }
    s <- summary(f$model)
    checks <- if (is.na(f$checks_passed)) {
      if (isTRUE(st$residual_checks)) "residual checks not available" else ""
    } else if (f$checks_passed) {
      "residual checks passed"
    } else {
      "no candidate passed all the residual checks (see $selection)"
    }
    cat(sprintf("  %s: %s (%s), %d observations, deviance explained %.0f%%%s\n", f$response,
                f$family, f$link, f$n_obs, 100 * s$dev.expl,
                if (nzchar(checks)) paste0("; ", checks) else ""))
    if (!is.null(f$k_raised) && nrow(f$k_raised) > 0L) {
      cat(sprintf("    basis enlarged: %s\n",
                  paste(sprintf("%s %d -> %d", f$k_raised$smooth, f$k_raised$from,
                                f$k_raised$to), collapse = "; ")))
    }
    if (!is.null(f$k_check) && any(f$k_check$too_small)) {
      low <- f$k_check[f$k_check$too_small, , drop = FALSE]
      why <- if (!isTRUE(st$adapt_k)) {
        "; `adapt_k = TRUE` would enlarge it"
      } else if (all(low$at_levels %in% TRUE)) {
        ", but it has as many functions as its stressor has levels"
      } else {
        ""
      }
      cat(sprintf("    the basis of %s seems too small%s (see $k_check)\n",
                  paste(unique(low$smooth), collapse = ", "), why))
    }
  }
  invisible(x)
}

#' @export
print.must_surfaces <- function(x, n = 10L, ...) {
  s <- x$settings
  spec <- x$fit$design$spec
  local <- identical(s$type, "local")
  cat(sprintf(paste0(
    "<must_surfaces> %s over %s x %s; %d x %d grid; simultaneous %s%% bands ",
    "from %d draws (seed %s)\n"), if (local) "local interactions" else "interactions",
    spec$stressors[[1L]], spec$stressors[[2L]], s$n_grid,
    s$n_grid, format(100 * (1 - s$alpha)), s$n_sim, s$seed))
  tab <- x$surfaces
  if (is.null(tab) || nrow(tab) == 0L) {
    cat("No surfaces.\n")
    return(invisible(x))
  }
  show <- data.frame(response = tab$response, stringsAsFactors = FALSE)
  if (length(spec$by) > 0L) show$context <- tab$context
  if (!all(is.na(tab$time))) show$time <- tab$time
  show$null_model <- tab$null_model
  pct <- function(v) ifelse(is.na(v), "-", sprintf("%.0f%%", 100 * v))
  show$p_global <- ifelse(is.na(tab$p_global), "-", format.pval(tab$p_global, digits = 2))
  show$detected <- pct(tab$detected)
  show$`+S` <- pct(tab$share_plusS)
  show$`-S` <- pct(tab$share_minusS)
  show$`+A` <- pct(tab$share_plusA)
  show$`-A` <- pct(tab$share_minusA)
  show$AD <- pct(tab$share_AD)
  if (local && !is.null(tab$average)) {
    show$average <- ifelse(
      is.na(tab$average), "-",
      sprintf("%.3g [%.3g, %.3g]", tab$average, tab$average_lower, tab$average_upper)
    )
  }
  cat("\n")
  print(utils::head(show, n), row.names = FALSE)
  if (nrow(show) > n) {
    cat(sprintf("... %d more rows in $surfaces\n", nrow(show) - n))
  }
  if (!is.null(s$shrink_mismatch) && nrow(s$shrink_mismatch) > 0L) {
    cat(paste0("Note: ", surf_shrink_message(s$shrink_mismatch), "\n"))
  }
  cat(paste0(
    "detected: share of the surface where the simultaneous band excludes zero; ",
    "+S to AD: shares in each class of classify_interactions()",
    if (local) {
      paste0(
        " from the local slopes; average: mean local interaction over the observations ",
        "(per unit of each stressor), with its ", format(100 * (1 - s$alpha)),
        "% interval.\n"
      )
    } else {
      ".\n"
    }
  ))
  invisible(x)
}

#' Draw an interaction surface
#'
#' Draws, for one response, null model and surface (`by` group and sampling
#' time), the interaction estimated by [estimate_surfaces()] over the two
#' gradients (net deviations or local interactions) as a heat map with
#' isolines (contour lines of equal interaction), outlining the regions where
#' the simultaneous band excludes zero; or the class of
#' [classify_interactions()] at every point.
#'
#' @param x A `must_surfaces` object from [estimate_surfaces()].
#' @param type `"interaction"` (default) for the estimate, `"relative"` for
#'   the relative deviation (net deviations only), or `"class"` for the
#'   classes.
#' @param response,null_model,context,time The surface to draw. Defaults:
#'   the first of each in `x$surfaces`; for `time`, `"overall"` when there
#'   is an average over times.
#' @param n_levels Approximate number of isolines. Default 10.
#' @param points If `TRUE` (default), marks the observed combinations of
#'   levels.
#' @param main Title. Default: the response, null model and surface.
#' @param palette Colours: `NULL` (default) for the option `must.palette`
#'   (`"must"`, the palette of the package, unless set otherwise), the name
#'   of a palette of [grDevices::hcl.colors()] such as `"viridis"`, a vector
#'   of colours or a function of the number of colours (see
#'   [must_palette()]).
#' @param ... Not used.
#'
#' @return Invisibly, the rows of `x$grid` that were drawn.
#'
#' @details With the palette of the package, negative interactions are
#'   brick red and positive ones blue, on a scale symmetric about zero, and
#'   the thick line encloses the points with a detected interaction
#'   (simultaneous band excluding zero). In the class map, positive
#'   interactions are blue (synergism) and teal (antagonism), negative ones
#'   brick red (synergism) and orange (antagonism), and points without a
#'   detected deviation white. Points outside the observed region are light
#'   grey.
#'
#' @seealso [autoplot.must_surfaces()] for the same maps with ggplot2, in
#'   panels.
#' @examples
#' jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
#'                     copper = c(0, 5, 10, 20, 40), jar = 1:2)
#' withr::with_seed(1, {
#'   jars$biomass <- stats::rgamma(nrow(jars), shape = 25,
#'     scale = 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
#'                       0.002 * jars$temperature * jars$copper) / 25)
#' })
#' design <- describe_design(jars, c("temperature", "copper"),
#'   control = c(temperature = "0", copper = "0"))
#' fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
#'                     quiet = TRUE)
#' surf <- estimate_surfaces(fit, null_models = "MU", n_grid = 20, n_sim = 500,
#'                           seed = 1)
#' plot(surf)
#' plot(surf, type = "class")
#' @export
plot.must_surfaces <- function(x, type = "interaction", response = NULL, null_model = NULL,
                               context = NULL, time = NULL, n_levels = 10L, points = TRUE,
                               main = NULL, palette = NULL, ...) {
  check_choice(type, c("interaction", "relative", "class"))
  palette <- resolve_palette(palette, call = sys.call())
  check_number(n_levels, lower = 2)
  check_flag(points)
  grid <- x$grid
  if (is.null(grid) || nrow(grid) == 0L) {
    abort_input("There is no surface to draw.")
  }
  spec <- x$fit$design$spec
  s1 <- spec$stressors[[1L]]
  s2 <- spec$stressors[[2L]]
  pick <- function(value, column, arg) {
    choices <- unique(grid[[column]])
    if (is.null(value)) {
      if (identical(column, "time") && "overall" %in% choices) return("overall")
      return(choices[[1L]])
    }
    check_choice(as.character(value), as.character(choices), arg = arg)
    as.character(value)
  }
  response <- pick(response, "response", "response")
  grid <- grid[grid$response == response, , drop = FALSE]
  null_model <- pick(null_model, "null_model", "null_model")
  grid <- grid[grid$null_model == null_model, , drop = FALSE]
  context <- pick(context, "context", "context")
  grid <- grid[grid$context == context, , drop = FALSE]
  if (!all(is.na(grid$time))) {
    time <- pick(time, "time", "time")
    grid <- grid[grid$time %in% time, , drop = FALSE]
  } else {
    time <- NULL
  }
  if (identical(type, "class") && identical(null_model, "DO")) {
    abort_input("The dominance model has no classes (see classify_interactions()).")
  }
  local <- identical(x$settings$type, "local")
  if (local && identical(type, "relative")) {
    abort_input(paste(
      "Local interactions have no relative deviation: draw `type = \"interaction\"` or",
      "`type = \"class\"`."
    ))
  }
  shown <- grid$status %in% c("ok", "control")
  if (!any(grid$status == "ok")) {
    abort_input(sprintf("The interaction under %s was not estimated on this surface (%s).",
                        null_model, paste(unique(grid$status), collapse = ", ")))
  }
  g1 <- sort(unique(grid[[s1]]))
  g2 <- sort(unique(grid[[s2]]))
  at <- cbind(match(grid[[s1]], g1), match(grid[[s2]], g2))
  as_matrix <- function(v) {
    z <- matrix(NA_real_, length(g1), length(g2))
    z[at] <- v
    z
  }
  pal <- plot_palette(palette)
  if (is.null(main)) {
    main <- paste0(response, ": ", null_model_name(null_model),
                   if (local) ", local interaction" else "",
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
  alpha <- x$settings$alpha
  # Points outside the region that the design covers, in light grey.
  shade_missing <- function(z) {
    if (anyNA(z)) {
      graphics::image(g1, g2, ifelse(is.na(z), 1, NA), col = pal$na, add = TRUE,
                      useRaster = FALSE)
    }
  }
  if (identical(type, "class")) {
    cols <- pal$classes[surf_class_order]
    value <- match(grid$class, names(cols))
    value[!shown | grid$status == "control"] <- NA
    z <- as_matrix(value)
    z[as_matrix(as.numeric(grid$status == "control")) %in% 1] <- 3
    graphics::image(g1, g2, z, col = cols, breaks = seq(0.5, 5.5, by = 1),
                    xlab = s1, ylab = s2, main = main, useRaster = FALSE)
    shade_missing(z)
    graphics::mtext(sprintf("Classes of Piggott et al. (2015)%s, simultaneous %s%% tests",
                            if (local) " from the local slopes" else "",
                            format(100 * (1 - alpha))),
                    side = 3, line = 0.3, adj = 0, cex = 0.75, col = pal$soft)
    surf_draw_points(x, s1, s2, points, context, pal)
    graphics::box(col = pal$soft)
    graphics::par(mar = c(4.2, 0.2, 3.6, 0.2))
    graphics::plot.new()
    graphics::legend("left", legend = c("+S more positive", "-A less negative",
                                        "AD none detected", "+A less positive",
                                        "-S more negative"),
                     fill = cols, border = pal$soft, bty = "n", text.col = pal$ink,
                     cex = 0.8, title = "Class", title.col = pal$ink, title.adj = 0,
                     y.intersp = 1.3)
    return(invisible(grid))
  }
  value <- if (identical(type, "relative")) grid$relative else grid$estimate
  value[!shown] <- NA
  if (identical(type, "relative")) value[grid$status == "control" & shown] <- 0
  z <- as_matrix(value)
  top <- max(abs(z), na.rm = TRUE)
  if (!is.finite(top) || top == 0) top <- 1
  n_col <- 101L
  cols <- pal$diverging(n_col)
  breaks <- seq(-top, top, length.out = n_col + 1L)
  graphics::image(g1, g2, z, col = cols, breaks = breaks, xlab = s1, ylab = s2, main = main,
                  useRaster = FALSE)
  shade_missing(z)
  if (sum(is.finite(z)) > 3L) {
    levels <- pretty(range(z, na.rm = TRUE), n_levels)
    levels <- levels[abs(levels) > 1e-12 * top]
    contour_within(g1, g2, z, levels = levels, col = pal$soft, lwd = 0.7, labcex = 0.65,
                   vfont = NULL)
  }
  # Outline of the points where the simultaneous band excludes zero.
  surface_row <- x$surfaces$response == response & x$surfaces$null_model == null_model &
    x$surfaces$context == context &
    (if (is.null(time)) is.na(x$surfaces$time) else x$surfaces$time %in% time)
  crit <- x$surfaces$critical[surface_row]
  detected <- FALSE
  if (length(crit) == 1L && is.finite(crit)) {
    excess <- abs(grid$estimate) / grid$se - crit
    excess[grid$status != "ok" | !is.finite(excess)] <- -crit
    detected <- any(excess > 0)
    surf_outline(g1, g2, as_matrix(excess), pal$ink)
  }
  surf_draw_points(x, s1, s2, points, context, pal)
  graphics::box(col = pal$soft)
  graphics::mtext(if (detected) {
    sprintf("Thick line: interaction detected (simultaneous %s%% band excludes 0)",
            format(100 * (1 - alpha)))
  } else {
    sprintf("No interaction detected (simultaneous %s%% band)", format(100 * (1 - alpha)))
  }, side = 3, line = 0.3, adj = 0, cex = 0.75, col = pal$soft)
  # Colour bar
  graphics::par(mar = c(4.2, 0.8, 3.6, 3.6))
  mids <- (breaks[-1L] + breaks[-length(breaks)]) / 2
  graphics::image(1, mids, matrix(mids, nrow = 1L), col = cols, breaks = breaks, axes = FALSE,
                  xlab = "", ylab = "", useRaster = FALSE)
  graphics::axis(4, las = 1, cex.axis = 0.8, col = pal$soft, col.axis = pal$ink)
  graphics::box(col = pal$soft)
  graphics::mtext(surf_scale_label(type, null_model, local), side = 4, line = 2.6,
                  cex = 0.75, col = pal$ink)
  invisible(grid)
}

# Order of the classes in the maps and their legends: from a positive
# deviation (blue: synergism, then antagonism) to a negative one (red).
surf_class_order <- c("+S", "-A", "AD", "+A", "-S")

surf_scale_label <- function(type, null_model, local = FALSE) {
  if (identical(type, "relative")) {
    return("Relative deviation (interaction / control)")
  }
  if (local) {
    return(switch(null_model,
                  MU = "Local interaction (log scale)",
                  "Local interaction (response units)"))
  }
  switch(null_model,
         MU = "Interaction (log scale)",
         BL = , SAM = "Interaction (relative to the control)",
         "Interaction (response units)")
}

# Contour lines of `z` added to a plot at the `levels` that lie strictly within
# its finite range: contour() draws no line at the others, and on a flat
# surface it warns that all z values are equal.
contour_within <- function(x, y, z, levels, ...) {
  v <- z[is.finite(z)]
  levels <- levels[levels > min(v, Inf) & levels < max(v, -Inf)]
  if (length(v) <= 3L || length(levels) == 0L) {
    return(invisible(NULL))
  }
  graphics::contour(x, y, z, levels = levels, add = TRUE, ...)
}

# Contour of the excess of |t| over the critical value at zero, closed along
# the edges of the grid, where contour() stops: segments of each edge where
# the excess is positive, ending where it crosses zero (by the same linear
# interpolation as contour()).
surf_outline <- function(g1, g2, ez, col) {
  if (!any(ez > 0)) {
    return(invisible())
  }
  contour_within(g1, g2, ez, levels = 0, drawlabels = FALSE, lwd = 2.2, col = col)
  runs <- function(v, pos) {
    inside <- v > 0
    out <- list()
    i <- 1L
    n <- length(v)
    while (i <= n) {
      if (!inside[[i]]) {
        i <- i + 1L
        next
      }
      j <- i
      while (j < n && inside[[j + 1L]]) j <- j + 1L
      cross <- function(a, b) pos[[a]] + (0 - v[[a]]) / (v[[b]] - v[[a]]) * (pos[[b]] - pos[[a]])
      out[[length(out) + 1L]] <- c(if (i > 1L) cross(i - 1L, i) else pos[[i]],
                                   if (j < n) cross(j, j + 1L) else pos[[j]])
      i <- j + 1L
    }
    out
  }
  n1 <- length(g1)
  n2 <- length(g2)
  for (r in runs(ez[, 1L], g1)) graphics::segments(r[[1L]], g2[[1L]], r[[2L]], g2[[1L]], lwd = 2.2, col = col)
  for (r in runs(ez[, n2], g1)) graphics::segments(r[[1L]], g2[[n2]], r[[2L]], g2[[n2]], lwd = 2.2, col = col)
  for (r in runs(ez[1L, ], g2)) graphics::segments(g1[[1L]], r[[1L]], g1[[1L]], r[[2L]], lwd = 2.2, col = col)
  for (r in runs(ez[n1, ], g2)) graphics::segments(g1[[n1]], r[[1L]], g1[[n1]], r[[2L]], lwd = 2.2, col = col)
  invisible()
}

surf_draw_points <- function(x, s1, s2, points, context, pal) {
  if (!points) {
    return(invisible())
  }
  data <- x$fit$data
  spec <- x$fit$design$spec
  keep <- if (length(spec$by) > 0L) {
    design_model_frame(data, x$fit$design)$.context == context
  } else {
    rep(TRUE, nrow(data))
  }
  pts <- unique(data.frame(a = as.numeric(as.character(data[[s1]][keep])),
                           b = as.numeric(as.character(data[[s2]][keep]))))
  graphics::points(pts$a, pts$b, pch = 20, cex = 0.6, col = pal$ink)
  invisible()
}
