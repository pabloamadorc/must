# Plot the planning of the number of units

Draws, for one contrast set and null model, the rates of
[`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md)
against the number of units per treatment combination: the share of the
experiments that detected an interaction (type I error without
interaction, power with one), the resolution of the design and the
exaggeration of the detected interactions.

## Usage

``` r
# S3 method for class 'must_plan'
plot(
  x,
  set_id = NULL,
  null_model = NULL,
  context = NULL,
  time = NULL,
  estimand = "net",
  ...
)
```

## Arguments

- x:

  A `must_plan` object from
  [`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md).

- set_id, null_model, context, time, estimand:

  The interaction to draw. Defaults: the first contrast set, null model
  and context, the average over times (`"overall"`) when there are
  sampling times, and `"net"`.

- ...:

  Not used.

## Value

Invisibly, the rows of `x$results` that were drawn.

## See also

[`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md).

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
  estimate_args = list(n_sim = 300), seed = 1, quiet = TRUE)
plot(plan)
```
