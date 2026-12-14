# Plot the rates of a simulated design

Draws, for one contrast set (and sampling time), the share of the
simulated experiments in which
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
detected an interaction, against the simulated deviation, for each null
model analysed: a power curve, whose value at the true null model's zero
deviation is its type I error.

## Usage

``` r
# S3 method for class 'must_simulation'
plot(
  x,
  set_id = NULL,
  context = NULL,
  time = NULL,
  estimand = "net",
  null_model = NULL,
  main = NULL,
  palette = NULL,
  ...
)
```

## Arguments

- x:

  A `must_simulation` object from
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md).

- set_id:

  Contrast set to draw (as in `x$results$set_id`). Default: the first
  one.

- context:

  For designs with `by` groups, the group of the set (as in
  `x$results$context`). Default: the first one.

- time:

  For designs with sampling times, the time to draw (as in
  `x$results$time`). Default: `"overall"`, the average over times, when
  the set has it, otherwise its first time.

- estimand:

  `"net"` (default) or `"pure"`.

- null_model:

  Null models to draw. Default: all those analysed.

- main:

  Title. Default: the levels of the set.

- palette:

  Colours: `NULL` (default) for the option `must.palette` (`"must"`, the
  palette of the package, unless set otherwise), the name of a palette
  of
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)
  such as `"viridis"`, a vector of colours or a function of the number
  of colours (see
  [`must_palette()`](https://pabloamadorc.github.io/must/reference/must_palette.md)).

- ...:

  Not used.

## Value

Invisibly, the rows of `x$results` that were drawn.

## Details

Filled points are powers (the true interaction is not zero), open points
type I errors; bars span two Monte Carlo standard errors on each side,
and the dashed line marks `alpha`.

## See also

[`autoplot.must_simulation()`](https://pabloamadorc.github.io/must/reference/autoplot.must_simulation.md)
for the same plot with ggplot2, in panels.

## Examples

``` r
jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
                    replicate = 1:4, stringsAsFactors = FALSE)
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"))
sim <- simulate_design(jars, design, control_mean = 10,
  effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
  family = "gaussian", parameters = list(sd = 1), deviation = c(-0.3, 0),
  families = list(gaussian = stats::gaussian()), n_experiments = 4,
  seed = 1, quiet = TRUE)
plot(sim)
```
