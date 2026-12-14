# Simulate gradient experiments to estimate the power of response surfaces

Simulates experiments with the levels, the replication and the sampling
times of a planned gradient design (two stressors at many levels), from
effects of the stressors that you set, and analyses each one as the real
data would be analysed:
[`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md),
then
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md).
For each surface (`by` group and sampling time) and null model it
returns how often an interaction was detected somewhere on the surface
(the type I error when the null model holds, the power when it does
not), which share of the surface was detected, how often an interaction
was detected where there is none or with the wrong sign, and whether the
simultaneous bands contained the true surface; and, at every point of
the grid, how often the interaction there was detected: a map of power
over the two gradients. With `estimate_args = list(type = "local")`, the
same for the local interactions, and for their average over the
observations; designs without control units (a Latin hypercube) are
simulated only so.

## Usage

``` r
simulate_surfaces(
  data,
  design,
  control_mean,
  effects,
  family,
  parameters = list(),
  sensitivity = FALSE,
  deviation,
  deviation_weights = NULL,
  truth = NULL,
  null_models = "AD",
  margin = NULL,
  alpha = 0.05,
  n_experiments = 200L,
  random_sd = NULL,
  time_correlation = NULL,
  families = NULL,
  residual_checks = FALSE,
  fit_args = list(),
  estimate_args = list(),
  cores = 1L,
  seed = NULL,
  quiet = FALSE
)
```

## Arguments

- data:

  The planned layout: a data frame with one row per observation and the
  columns of the design, without responses; the data given to
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md).

- design:

  The output of
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  for `data`, with two stressors whose levels are numbers, as
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  needs. Designs with problems are not simulated.

- control_mean:

  Mean response in the control (every stressor at its control level), on
  the scale of the response: individuals per sample, a biomass or, for
  `"binomial"` and `"beta-binomial"`, a probability (with
  `sensitivity = TRUE`, the probability of the complement: survival when
  the response is mortality). Either a positive number, or a data frame
  with a column `control_mean` and one or more of the `time` and `by`
  columns of the design, with one row for each of their values (or
  combinations of values) in the design: for a control that changes over
  time or among groups. A column left out means the same mean at all its
  values.

- effects:

  Named list with, for each of the two stressors, its effect alone as a
  function of the dose (the level minus the control level): the mean
  response with that stressor alone relative to the control mean (1 = no
  effect), such as `function(x) 1 / (1 + (x / 10)^2)`. Functions give
  the true surface between the levels of the design. As in
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md),
  they may take arguments named after the `time` and `by` columns of the
  design.

- family:

  Distribution of the simulated responses: `"gaussian"`, `"poisson"`,
  `"negative.binomial"`, `"gamma"`, `"lognormal"`, `"tweedie"`,
  `"binomial"` or `"beta-binomial"`. Its parameters go in `parameters`.

- parameters:

  Named list with the parameters of `family` (see "Distributions"): `sd`
  (gaussian), `size` (negative binomial), `cv` (gamma and lognormal),
  `phi` and `power` (Tweedie), `trials` (binomial) or `trials` and `phi`
  (beta-binomial). Poisson needs none.

- sensitivity:

  If `TRUE`, an increase in the simulated response means sensitivity
  (mortality, damage) rather than tolerance, and it is analysed with
  `sensitivity` in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
  Default `FALSE`. For a proportion (`"binomial"` and
  `"beta-binomial"`), the null models apply to its complement, as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):
  `control_mean`, `effects`, `deviation` and `deviation_weights`
  describe the complement (survival, when the response is mortality) and
  the simulated responses are its complement (dead out of `trials`). For
  other responses, only the additive null model applies (`truth` and
  `null_models` must be `"AD"`): the effects are increases (values
  above 1) and a positive deviation is a combination above the additive
  expectation (more damage).

- deviation:

  Numeric vector with the deviations from `truth` to simulate, each one
  a scenario: the mean of a combination is what `truth` expects from the
  stressors alone plus `deviation` times its weight (see
  `deviation_weights`) times the control mean. `0` simulates no
  interaction. No default: which deviation matters is a scientific
  decision.

- deviation_weights:

  `NULL` (default) or a function giving the weight of the deviation at
  each combination of doses. With `NULL`, the weight of a combination is
  \|1 - w_a\| \|1 - w_b\|, the product of the effects of the two
  stressors alone (w_a and w_b, relative to the control), divided by its
  largest value among the combinations of the design: the deviation then
  changes smoothly over the surface, vanishes where either stressor has
  no effect and is `deviation` (as a share of the control mean) where
  both act most strongly, as the difference between the multiplicative
  and the additive expectations does. A function receives a table of
  combinations (their stressor columns as text, the `time` and `by`
  columns, `n_stressed` and `expected`, the relative response that
  `truth` expects) and returns their weights, as in
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md);
  it is called for the combinations of the design and for the points of
  the grid of
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md),
  where it gives the true surface.

- truth:

  Null model by which the effects of the stressors alone combine in the
  simulated data: `"AD"`, `"MU"`, `"BL"`, `"DO"`, `"SAM"` or `"CA"`, as
  in
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md).
  Default: the first of `null_models`.

- null_models:

  Null models with which every experiment is analysed, as in
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md):
  any of `"AD"`, `"MU"`, `"BL"`, `"DO"` and `"SAM"`. Default `"AD"`.

- margin:

  `NULL` (default) or the equivalence margin given to
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md):
  with it, the average share of the surface that reaches each verdict is
  reported too.

- alpha:

  Level of the simultaneous tests of
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md).
  Default 0.05.

- n_experiments:

  Number of experiments simulated in each scenario. Default 200.

- random_sd:

  `NULL` (default) or a named numeric vector with the standard
  deviations of random intercepts, on the scale of the link function
  (see "Distributions"): for the experimental units, named after the
  `unit` column of the design (variation shared by the subsamples and by
  the samplings of a unit), and for each `groups` column (blocks, rooms,
  whole plots).

- time_correlation:

  `NULL` (default) or, in a design with sampling times, a number from 0
  to 1 (1 excluded): the correlation between the random effects of a
  unit at two consecutive sampling times, which then follow a
  first-order autoregressive process over the times (correlation
  `time_correlation^k` at k times apart; the times are treated as
  equally spaced), with the standard deviation of the unit in
  `random_sd` at each time. With `NULL` the random intercept of a unit
  is the same at every time (the structure that
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  fits by default).

- families:

  `NULL` (default) or a named list of family objects, passed to
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md):
  with `NULL`, the candidate distributions are those that
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  chooses from the values of each response.

- residual_checks:

  Passed to
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md).
  `FALSE` (default) skips the DHARMa checks, which take most of the time
  of a fit; `TRUE` needs DHARMa 0.5.1 or later.

- fit_args, estimate_args:

  Named lists of further arguments for
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  (`interaction`, `k`, `adapt_k` or `n_sim_residuals`) and
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  (such as `type`, `n_grid`, `n_sim`, `too_far`, `overall` or
  `sam_shape`). Unless given here, `n_grid = 20` and `n_sim = 1000`,
  which make each experiment several times faster than the defaults of
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  with little change in the rates. The arguments that
  `simulate_surfaces()` sets (the data, responses, design, families,
  residual checks, null models, margin, alpha, sensitivity and seeds)
  cannot be given here.

- cores:

  Number of R processes that analyse the experiments: 1 (default)
  analyses them in this session; more start that many background R
  sessions (which need must installed) and analyse batches of 20
  experiments in parallel, with the same results.

- seed:

  `NULL` (default) or a whole number. The simulation runs with this seed
  through
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html),
  which restores the random number state of the session afterwards. With
  `NULL`, a seed is drawn from the session's random number stream;
  either way it is stored in `settings$seed`, so the simulation can be
  repeated exactly.

- quiet:

  If `FALSE` (default), a message reports the progress of the
  simulation.

## Value

An object of class `must_surface_simulation`, a list with:

- `results`: one row per scenario, null model, surface (`context` and
  the `by` columns, `time`): `deviation`, `truth`, `null_model`,
  `true_max` and `true_relative_max` (the largest absolute true
  interaction and relative deviation over the points of the grid; local
  interactions have no relative deviation), `quantity` (`"type I error"`
  when the true interaction is zero everywhere, `"power"` otherwise),
  `n_experiments`, `n_estimated` (experiments in which the surface was
  estimated), `detected` (share of them in which the interaction was
  detected somewhere on the surface: the global test of
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  below `alpha`), `detected_mc_se` (its Monte Carlo standard error),
  `share_detected` (average share of the surface with a detected
  interaction), `false_detected` (share of the experiments that detected
  an interaction at some point where the true interaction is zero or has
  the other sign), `coverage` (share of the experiments whose
  simultaneous band contained the true interaction at every point) and,
  with a `margin`, `share_equivalent` (average share of the surface
  found equivalent to the null model). For local interactions, also
  `true_average` (the true average local interaction over the
  observations), `mean_average` (the mean of its estimates),
  `average_detected` (share of the experiments whose average differs
  from zero: its type I error or power) and `average_coverage` (share
  whose interval contained the true average).

- `power`: one row per scenario, null model, surface and point of the
  grid where the interaction is estimated, with the two stressor
  columns, `true_estimate`, `n_estimated`, `detected` (share of the
  experiments in which the interaction at that point was detected),
  `detected_positive`, `detected_negative` and `mean_estimate`.

- `experiments`: one row per simulated experiment, null model and
  surface, with `p_global`, `detected`, `share_detected`, `covered`,
  `false_detected`, `status` and the `family` selected; for local
  interactions, also `average`, `average_lower`, `average_upper` and
  `average_detected`.

- `truth`: the true mean of every treatment combination of the design in
  each scenario, as in
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md).

- `design`, `settings` (the arguments, the seed and the versions of
  must, R and mgcv) and `diagnostics` (`failed`, `families` and
  `elapsed`, as in
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)).

## Details

**How the data are generated.** As in
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md):
the mean of a combination is the control mean times the relative
response that `truth` expects from the effects of the two stressors
alone, plus `deviation` times its weight times the control mean, and the
responses are drawn from `family` with the random intercepts of
`random_sd`. The true interaction at each point of the grid comes from
the same rule applied to the functions of `effects` at the doses of that
point, with the formulas of
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
(for local interactions, the cross derivative of that true surface, by
the same central differences; it is exactly zero where `truth` is the
null model and `deviation` is zero); the average over times
(`time = "overall"`) is the average of the true interactions at each
time. Without control units, `control_mean` is the mean that the design
would have at the control.

**What is counted.** An interaction is detected on a surface when the
global test of
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
(`p_global`, the largest standardized interaction over the surface) is
below `alpha`; this is equivalent to a simultaneous band that excludes
zero at some point. With a true interaction of zero everywhere, its
share is the familywise type I error over the surface. `coverage` checks
the simultaneous bands against the true surface: it should be near
`1 - alpha` when the model describes the data well. The map in `power`
tells where on the gradients an interaction of the simulated size is
found, which helps to choose the levels of a design.

## Computing time

Each experiment is a model fit and its estimates over the grid: about a
second for a single surface with the default settings here, more with
sampling times, `by` groups, random effects or several null models.
`cores` analyses batches of experiments in parallel; fixed `families`
avoid fitting several candidates.

## See also

[`plot.must_surface_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_surface_simulation.md)
to draw the map of power.

## Examples

``` r
# \donttest{
# Five temperatures and five copper concentrations, two jars each
jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
                    copper = c(0, 5, 10, 20, 40), jar = 1:2)
design <- describe_design(jars, c("temperature", "copper"),
  control = c(temperature = "0", copper = "0"))
# Biomass falls exponentially with each stressor; the multiplicative
# model holds (deviation 0) or the combination falls below it by up to
# 15% of the control (-0.15). (10 experiments only show the output; use
# 200 or more.)
sim <- simulate_surfaces(jars, design, control_mean = 100,
  effects = list(temperature = function(x) exp(-0.06 * x),
                 copper = function(x) exp(-0.02 * x)),
  family = "gamma", parameters = list(cv = 0.2), deviation = c(0, -0.15),
  null_models = "MU", families = list(gamma = stats::Gamma("log")),
  n_experiments = 10, seed = 1, quiet = TRUE)
sim
#> <must_surface_simulation> 10 experiments per scenario (seed 1)
#> Design: temperature x copper, 5 x 5 levels
#> Simulated: gamma; stressors alone combine as MU; deviation 0, -0.15 (times the product of the single effects, 1 where they are largest)
#> Analysis: fit_surfaces() and estimate_surfaces(); null models MU; simultaneous tests at 0.05
#> 
#>  deviation null_model true_max         rate detected mc_se share false coverage
#>          0         MU        0 type I error    0.000 0.000 0.000 0.000    1.000
#>      -0.15         MU     0.15        power    0.900 0.095 0.467 0.000    0.800
#>   n
#>  10
#>  10
#> true_max: largest true relative deviation on the surface; detected: share of experiments with an interaction detected somewhere; share: average share of the surface detected; false: detections where the truth is zero or of the other sign; coverage: simultaneous bands containing the whole true surface.
plot(sim, deviation = -0.15)

# }
```
