# Plan the number of units of an experiment

Repeats
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
on the same design with different numbers of units per treatment
combination, and gives for each the resolution, power, type I error,
exaggeration and sign errors of the interactions and, with an
equivalence margin, the shares of each verdict: what an experiment of
each size can tell about an interaction, before it is run.

## Usage

``` r
plan_units(data, design, units, ..., target = NULL, quiet = FALSE)
```

## Arguments

- data, design:

  A template of the planned experiment and its description from
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md),
  as in
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md).
  The first unit of each treatment combination (in each `by` group),
  with all its sampling times, is copied to make the designs with
  `units` units per combination, which are described again with the
  settings of `design`. Designs with `groups` or `shared` rows are not
  supported: build a template for each size and give each to
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md).

- units:

  Numbers of units per treatment combination to compare: whole numbers,
  at least 2.

- ...:

  Arguments of
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  (`control_mean`, `effects`, `family`, `deviation`, `null_models`,
  `margin`, `n_experiments`, `families`, `estimate_args`, `cores`,
  `seed`, ...), the same for every number of units. With a `seed`, every
  size uses it, so that the comparison between sizes is less noisy.

- target:

  Optional: a target resolution, a positive number on the scale of the
  relative deviation (0.25 means 25% of the reference cell). The output
  then gives, for each interaction, the fewest units whose median
  resolution is at most `target`. Default `NULL`.

- quiet:

  If `FALSE` (default), reports each size as it is simulated.

## Value

An object of class `must_plan`, a list with `results` (the `results` of
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
for every number of units, with the column `units` first), `target`
(with a `target`: one row per contrast set, null model, sampling time
and estimand, with the resolution of each size and `units_needed`, the
fewest units that reach it, `NA` if none does; `NULL` otherwise),
`simulations` (the
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
object of each size, named by its number of units) and `settings`.
[`print()`](https://rdrr.io/r/base/print.html) shows the rates by size
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them.

## Details

The resolution of a design is the half-width of the interval of the
relative deviation (see "Resolution and magnitude" in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)):
a deviation of that size is detected in about half of the experiments.
It shrinks roughly with the square root of the number of units, and it
is the quantity to plan for: a design is informative about an
interaction when its resolution is smaller than the deviations that
matter, and an equivalence margin can only be met when it is wider than
about the resolution. Below that, detected interactions exaggerate the
true deviation (`exaggeration`), whichever inference is used. Choose
`units` and `margin` with the question in mind, before the experiment,
rather than the significance level after it.

## See also

[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md),
[`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md),
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

## Examples

``` r
jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
                    replicate = 1:3, stringsAsFactors = FALSE)
jars$jar <- seq_len(nrow(jars))
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar")
plan <- plan_units(jars, design, units = c(3, 6),
  control_mean = 50, effects = list(salinity = c(high = 0.6), warming = c(yes = 0.7)),
  family = "gaussian", parameters = list(sd = 10), deviation = c(0, 0.3),
  families = list(gaussian = gaussian()), n_experiments = 5,
  estimate_args = list(n_sim = 300), target = 0.3, seed = 1, quiet = TRUE)
plan
#> <must_plan> 3, 6 units per treatment combination; 5 experiments per size and deviation
#> Null models: AD; detected when the adjusted p < 0.05
#> 
#>  units deviation null_model set         rate detected resolution exaggeration
#>      3         0         AD S01 type I error    0.000       0.43            -
#>      3       0.3         AD S01        power    0.200       0.50          1.6
#>      6         0         AD S01 type I error    0.000       0.32            -
#>      6       0.3         AD S01        power    0.800       0.33          1.3
#>  wrong_sign
#>           -
#>       0.000
#>           -
#>       0.000
#> resolution: median half-width of the intervals of the relative deviation; exaggeration and wrong_sign: of the detected interactions.
#> 
#> Fewest units for a resolution of at most 0.3:
#>  set null_model units_needed
#>  S01         AD  not reached
plot(plan)
```
