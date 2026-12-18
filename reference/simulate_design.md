# Simulate experiments to estimate power and type I error

Simulates experiments with the treatment combinations, the replication
and the sampling times of a planned design, from effects of the
stressors that you set, and analyses each one as the real data would be
analysed:
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md),
then
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
For each contrast set, sampling time, null model and estimand it returns
how often an interaction was detected: the type I error when the null
model holds, the power when it does not and, with an equivalence
`margin`, how often each verdict of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
was reached. Before the experiment, it tells how many replicates and
samplings a design needs, which combinations of levels to include and
how large an interaction it can detect.

## Usage

``` r
simulate_design(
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

  The planned layout: a data frame with one row per observation (each
  experimental unit, or each subsample of a unit, at each sampling time)
  and the columns of the design, without responses; the data given to
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md).

- design:

  The output of
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  for `data`. Designs with problems are not simulated.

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

  Named list with, for each stressor of the design, its effect alone:
  the mean response with that stressor alone (the others at their
  control) relative to the control mean (1 = no effect, 0.6 = 40% lower,
  1.5 = 50% higher). Each element is one of:

  - a numeric vector named by level, with a value for every level other
    than the control, e.g. `c(high = 0.6)`: the same effect at every
    sampling time and in every `by` group;

  - for numeric levels, a function of the dose (the level minus the
    control level) that returns it, such as
    `function(x) 1 / (1 + (x / 10)^2)` (log-logistic with an EC50 of 10
    and slope 2). A function gives the effect at any dose, which
    concentration addition needs as `truth`, and at the doses of a
    mixture that were not tested alone (ray designs). Besides the dose,
    it may take arguments named after the `time` and `by` columns of the
    design, which receive the sampling time and the group, for
    dose-responses that change over time or among groups, e.g.
    `function(x, day) 1 / (1 + (x / ec50[as.character(day)])^2)`;

  - a data frame with columns `level` and `effect` and one or more of
    the `time` and `by` columns, for effects that change over time or
    among groups: one row per level other than the control and value (or
    combination of values) of those columns.

  Before a stressor is applied (the `baseline` times of
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md))
  its effect is 1, and a data frame has no rows for those times. With
  `sensitivity = TRUE` and a proportion, these are the effects on its
  complement (survival).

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
  a scenario, as a share of the control mean (of the same sampling time
  and `by` group): a combination of two or more stressors has the mean
  that `truth` expects from the stressors alone plus `deviation` times
  its weight in `deviation_weights` (1 by default) times the control
  mean. `0` simulates no interaction; `-0.2` a combination 20% of the
  control below the expectation (a synergism when the stressors lower
  the response). With the default weights it is the quantity of the
  relative deviation (`relative`) and of the `margin` of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
  No default: which deviation matters is a scientific decision.

- deviation_weights:

  Which combinations of two or more stressors deviate from `truth`, and
  by how much of `deviation`: `NULL` (default) for all of them, at every
  sampling time and in every `by` group, by the whole `deviation`; a
  data frame with a numeric column `weight` and one or more of the
  stressor, `time` and `by` columns, whose rows give the weight of the
  combinations, times and groups that match them (combinations that
  match no row do not deviate); or a function that takes the table of
  the combinations of two or more stressors at each sampling time and
  group (their stressor, `time` and `by` columns, `n_stressed` and
  `expected`, the relative response that `truth` expects) and returns
  their weights. With weights other than 0 and 1 the relative deviation
  of a combination is `deviation` times its weight.

- truth:

  Null model by which the effects of the stressors alone combine in the
  simulated data: `"AD"`, `"MU"`, `"BL"`, `"DO"`, `"SAM"` or `"CA"` (see
  "How the data are generated"). Default: the first of `null_models`.

- null_models:

  Null models with which every experiment is analysed, as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
  Default `"AD"`.

- margin:

  `NULL` (default) or the equivalence margin given to
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):
  with it, the share of the experiments that reach each verdict is
  reported too.

- alpha:

  Significance level applied to the adjusted p-values, as in
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md).
  Default 0.05.

- n_experiments:

  Number of experiments simulated in each scenario. Default 200: a rate
  near 5% then has a Monte Carlo standard error of about 1.5 percentage
  points, and one near 80% of about 3.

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

- families, residual_checks:

  Passed to
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).
  With `families = NULL` (default), the candidate distributions are
  those
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  chooses from the values of each response, as with real data.
  `residual_checks = FALSE` (default) skips the DHARMa checks, which
  take most of the time of a fit; `TRUE` needs DHARMa 0.5.1 or later.

- fit_args, estimate_args:

  Named lists of further arguments for
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  (such as `time_structure`, `dispersion` or `random`) and for
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  (such as `inference`, `n_sim`, `p_adjust`, `overall`, `curve` or
  `sam_shape`). The arguments that `simulate_design()` sets (the data,
  responses, design, null models, margin, sensitivity, seeds and
  progress) cannot be given here.

- cores:

  Number of R processes that analyse the experiments: 1 (default)
  analyses them in this session; more start that many background R
  sessions (which need must installed) and analyse batches of 20
  experiments in parallel. The simulated data and the seeds of each
  batch are drawn first, in order, so the results do not depend on
  `cores`.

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

An object of class `must_simulation`, a list with:

- `results`: one row per scenario, null model, contrast set, sampling
  time and estimand: `deviation` (the scenario), `truth`, `null_model`,
  `context` and the `by` columns, `time` (`NA` without sampling times,
  `"overall"` for the average over times), `set_id`, `order`,
  `stressors`, `levels`, `background`, `estimand`, `true_estimate` and
  `true_relative` (the interaction and its relative deviation computed
  from the true means, on the scales of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md);
  `NA` when the truth does not define them), `quantity`
  (`"type I error"` when the true interaction is zero, `"power"`
  otherwise), `n_experiments` (experiments simulated), `n_estimated`
  (those in which the interaction was tested), `detected` (share of them
  with an adjusted p-value below `alpha`), `detected_mc_se` (its Monte
  Carlo standard error), `detected_positive` and `detected_negative`
  (detected with a positive or a negative estimate), `mean_estimate`,
  `bias` (mean estimate minus the true one), `coverage` (share of the
  confidence intervals that contain the true interaction), `resolution`
  (median half-width of the intervals of the relative deviation: a
  deviation of this size is detected in about half of the experiments),
  `exaggeration` and `wrong_sign` (when the true interaction is not
  zero: the mean of \|estimate\| / \|true interaction\| among the
  interactions detected, and the share of them with the sign opposite to
  the true one, the type M and type S errors of Gelman & Carlin 2014)
  and, with a `margin`, `equivalent`, `negligible`, `deviation_verdict`
  and `inconclusive` (shares of each verdict).

- `experiments`: one row per simulated experiment, null model, set, time
  and estimand, with the estimates of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  (`estimate`, `lower`, `upper`, `relative`, `relative_lower`,
  `relative_upper`, `resolution`, `p_value`, `p_adjusted`,
  `p_equivalence_adjusted`, `status`), the `family` selected by
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md),
  whether the interaction was `detected` and its `verdict`.

- `truth`: the true mean of every treatment combination (in each `by`
  group and at each sampling time) in each scenario, with the number of
  units observed (`n_units`), the stressors away from their control and
  already applied (`n_stressed`), the `control_mean`, `expected` (the
  response relative to the control that `truth` expects from the
  stressors alone), the `weight` of the deviation (0 for fewer than two
  stressors), with `sensitivity = TRUE` for a proportion the
  `complement` on which the null models apply (to which `control_mean`,
  `expected` and `weight` refer), and `mean`.

- `design`, `settings` (the arguments, the seed and the versions of
  must, R and glmmTMB) and `diagnostics` (`failed`: experiments whose
  model could not be fitted, with the reason; `families`: how often each
  distribution was selected; `elapsed`: seconds spent analysing each
  scenario, added over the processes of `cores`).

## Details

**How the data are generated.** The mean of a stressor alone is the
control mean times its effect in `effects`. A combination of two or more
stressors, with effects w_i (relative to the control), has the mean of
the control times the relative response that `truth` expects, plus
`deviation` times its weight times the control mean:

- `"AD"`: 1 + sum(w_i - 1) (the effects add up in response units).

- `"MU"` and `"BL"`: prod(w_i) (relative effects multiply; the same
  generating rule).

- `"DO"`: min(w_i) (the combination is as low as its strongest stressor;
  effects must not raise the response).

- `"SAM"`: the survival that the stress addition model of Liess et
  al. (2016) predicts from the w_i, with the shape `sam_shape` of
  `estimate_args` (3.2 by default).

- `"CA"`: the response w at which the doses x_i of the mixture add up to
  one toxic unit, sum(x_i / D_i(w)) = 1, with D_i(w) the dose of
  stressor i alone that gives w (from the functions in `effects`; a
  stressor that never lowers the response to w adds nothing).

The control mean, the effects and the weights may change with the
sampling time and the `by` group; at each time only the stressors
already applied act. A scenario with `deviation = 0` therefore follows
`truth` exactly, and the share of experiments in which an interaction is
detected under that null model is its type I error. Analysed with
another null model, the same data usually deviate from it (the
multiplicative expectation is not the additive one), and that share is a
power: `results` gives the true interaction under every null model
analysed, computed from the true means with the formulas of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md),
and `quantity` says which rate each row is. The pure interactions of
three or more stressors are also computed from the true means: when
every combination deviates by the same amount, the pure interaction is
not zero (give `deviation_weights` to simulate, for instance, a
deviation of the three-stressor combination alone). The averages over
sampling times (`time = "overall"`) are the averages of the true
interactions at each time, as in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md);
with `inference = "resampling"`, whose test over all times is that there
is no interaction at any time, they count as a type I error only when
the interaction is zero at every time. Under concentration addition the
true interaction needs the functions of `effects` (it is `NA` with
values by level) and a reference at the control
(`background = "control"` in
[`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)).

**Responses whose increase means sensitivity.** With
`sensitivity = TRUE` and a proportion, such as the dead individuals out
of `trials`, the null models describe how the complement (the survivors)
responds, as
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
does with `sensitivity`: give the survival of the control and the
survival with each stressor alone relative to it (an insecticide that
raises mortality from 10% to 40% has an effect of 0.6 / 0.9 = 0.67), and
a deviation as a share of the control survival (-0.1: a combination
whose survival falls below the expectation by 10% of the control
survival, a synergism). The experiments are simulated as dead out of
`trials` and analysed through their complement, so `true_relative`,
`margin` and the estimates are on the scale of survival.

## Distributions

The random intercepts of `random_sd` are added to the mean on the scale
of the link function, as in the models of
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).

|  |  |  |  |
|----|----|----|----|
| `family` | Parameters | Variance | Link |
| `"gaussian"` | `sd` | `sd^2` | identity |
| `"poisson"` | none | mu | log |
| `"negative.binomial"` | `size` | mu + mu^2 / `size` | log |
| `"gamma"` | `cv` | (`cv` mu)^2 | log |
| `"lognormal"` | `cv` | (`cv` mu)^2 | log |
| `"tweedie"` | `phi`, `power` (1 to 2) | `phi` mu^`power` | log |
| `"binomial"` | `trials` | `trials` mu (1 - mu) | logit |
| `"beta-binomial"` | `trials`, `phi` | binomial times 1 + (`trials` - 1) / (`phi` + 1) | logit |

Binomial responses count successes (survivors) out of `trials`
individuals; their mean is a probability, and the models of
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
get `trials`. `trials` is a whole number or the name of a column of
`data` with the individuals of each observation. Tweedie responses are
compound Poisson-gamma (densities or biomass with zeros).

## What is counted

Each simulated experiment is analysed with
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
and
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
with the settings given, and an interaction is detected when its
p-value, adjusted across the contrast sets and sampling times of that
experiment as in the real analysis, is below `alpha` (the code `"+"` or
`"-"` of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)).
Rates are shares of the experiments in which the interaction was tested
(`n_estimated`): experiments whose model failed, or whose interaction
could not be estimated, are left out and counted in `diagnostics` and
`n_estimated`. With a `margin`, the verdicts are those of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md).

By default the distribution of each experiment is chosen as
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
would choose it, without the residual checks: the simulated rates then
include the effect of that choice (for example, a Poisson model selected
for overdispersed counts). Give `families` to analyse with a fixed
distribution.

## Choosing a design

Simulate each candidate design (more replicates, more levels, other
combinations, more samplings) with the same effects and compare their
rates. The interaction of a 2 x 2 factorial has twice the standard error
of the average effect of each stressor, so it needs far more replicates;
spreading the same units over more combinations answers how the
interaction changes with the levels, but estimates each combination less
precisely. Repeated samplings of the same units estimate the average
interaction over time (`"overall"`) better than one sampling when the
units vary independently of time (`random_sd`), but less so when their
random effects are strongly correlated over time (`time_correlation`).

## Computing time

Each experiment is a model fit and its estimates: a fraction of a second
for a 2 x 2 factorial with the default settings, more with many
combinations, sampling times or candidate distributions. glmmTMB before
version 1.1.12 runs a full garbage collection before each fit, which
makes the simulation several times slower (a message says so); update
it. Fixed `families` avoid fitting several candidates,
`estimate_args = list(inference = "delta")` is faster than the default
simulation (not with `"DO"`), especially under concentration addition, a
smaller `n_sim` in `estimate_args` shortens the default simulation, and
`cores` analyses batches of experiments in parallel.

## Assumptions

- Without `deviation_weights`, all the combinations of two or more
  stressors deviate from `truth` by the same share of the control mean.

- Observations are independent given the random intercepts of
  `random_sd` (and, with `time_correlation`, the autoregressive random
  effects of the units).

- Without `sensitivity`, an increase in the simulated response means
  tolerance (survival, abundance), as the null models other than AD
  assume.

## References

Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
type S (sign) and type M (magnitude) errors. *Perspectives on
Psychological Science*, 9(6), 641–651.
[doi:10.1177/1745691614551642](https://doi.org/10.1177/1745691614551642)

Liess, M., Foit, K., Knillmann, S., Schäfer, R. B., & Liess, H.-D.
(2016). Predicting the synergy of multiple stress effects. *Scientific
Reports*, 6, 32965.
[doi:10.1038/srep32965](https://doi.org/10.1038/srep32965)

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. [doi:10.1002/ece3.71959](https://doi.org/10.1002/ece3.71959)

## See also

[`plot.must_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_simulation.md)
to draw the rates,
[`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md)
to compare numbers of units and
[`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md)
for the same quantities from the estimates of an experiment.

## Examples

``` r
# A 2 x 2 factorial with five jars per combination
jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
                    replicate = 1:5, stringsAsFactors = FALSE)
jars$jar <- seq_len(nrow(jars))
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar")

# Biomass with a coefficient of variation of 20%; high salinity alone
# lowers it by 40% and warming alone by 20%. Under the multiplicative null
# model, how often is no interaction (deviation 0) wrongly flagged, and how
# often is a combination 20% of the control below the expectation found?
# (3 experiments per scenario only show the output; use 200 or more)
sim <- simulate_design(jars, design, control_mean = 10,
  effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
  family = "gamma", parameters = list(cv = 0.2), deviation = c(0, -0.2),
  null_models = "MU", families = list(gamma = stats::Gamma("log")),
  n_experiments = 3, seed = 1, quiet = TRUE)
sim
#> <must_simulation> 3 experiments per scenario (seed 1)
#> Design: 4 treatment combinations, 20 units
#> Simulated: gamma (cv = 0.2), control mean 10; stressors alone combine as MU
#> Deviation of the combinations (share of the control mean): 0, -0.2
#> Analysis: Gamma; null models MU; detected when the adjusted p < 0.05
#> 
#>  deviation null_model set true         rate detected mc_se n resolution
#>          0         MU S01    0 type I error    0.000 0.000 3       0.17
#>       -0.2         MU S01 -0.2        power    1.000 0.000 3       0.21
#>  exaggeration wrong_sign
#>             -          -
#>           0.9      0.000
#> 
#> Sets: S01 = salinity=high + warming=yes
#> true: the relative deviation that the true means give under each null model; resolution: median half-width of the intervals of the relative deviation; exaggeration and wrong_sign: of the detected interactions.
# \donttest{
# More experiments, and the additive null model as well
sim <- simulate_design(jars, design, control_mean = 10,
  effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
  family = "gamma", parameters = list(cv = 0.2), deviation = c(-0.2, 0),
  null_models = c("MU", "AD"), families = list(gamma = stats::Gamma("log")),
  n_experiments = 30, seed = 1, quiet = TRUE)
sim$results[, c("deviation", "null_model", "true_relative", "quantity",
                "detected")]
#>   deviation null_model true_relative     quantity   detected
#> 1      -0.2         MU         -0.20        power 0.93333333
#> 2      -0.2         AD         -0.12        power 0.13333333
#> 3       0.0         MU          0.00 type I error 0.06666667
#> 4       0.0         AD          0.08        power 0.13333333
plot(sim)


# The same jars sampled before the stressors (day 0) and on days 7 and 21:
# salinity acts more with time, the control grows, and the jars differ
# (random intercepts) with a correlation of 0.6 between consecutive days
days <- merge(jars, data.frame(day = c(0, 7, 21)))
timed <- describe_design(days, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar",
  time = "day", baseline = 0)
sim <- simulate_design(days, timed,
  control_mean = data.frame(day = c(0, 7, 21), control_mean = c(8, 10, 14)),
  effects = list(
    salinity = data.frame(level = "high", day = c(7, 21), effect = c(0.8, 0.5)),
    warming = c(yes = 0.8)),
  family = "gamma", parameters = list(cv = 0.2), deviation = -0.15,
  null_models = "MU", random_sd = c(jar = 0.2), time_correlation = 0.6,
  families = list(gamma = stats::Gamma("log")), n_experiments = 20,
  seed = 1, quiet = TRUE)
sim$results[, c("time", "true_relative", "detected")]
#>      time true_relative detected
#> 1       7         -0.15     0.00
#> 2      21         -0.15     0.05
#> 3 overall         -0.15     0.10
# }
```
