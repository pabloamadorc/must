# Plot simulated power with ggplot2

The rates of
[`plot.must_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_simulation.md)
and the power maps of
[`plot.must_surface_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_surface_simulation.md)
as ggplot objects. Several sets, sampling times, deviations or null
models are drawn as panels of one figure; the legend goes at the bottom.

## Usage

``` r
# S3 method for class 'must_simulation'
autoplot(
  object,
  set_id = NULL,
  context = NULL,
  time = NULL,
  estimand = "net",
  null_model = NULL,
  ncol = NULL,
  palette = NULL,
  ...
)

# S3 method for class 'must_surface_simulation'
autoplot(
  object,
  type = "power",
  deviation = NULL,
  null_model = NULL,
  context = NULL,
  time = NULL,
  ncol = NULL,
  palette = NULL,
  ...
)
```

## Arguments

- object:

  A `must_simulation` object from
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  or a `must_surface_simulation` object from
  [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md).

- set_id, context, time, null_model:

  What to draw. For a `must_simulation`, the sets and sampling times
  (one panel each), the `by` group and the null models (one line each);
  default: the first set and group, the average over times (or the first
  time) and all null models. For a `must_surface_simulation`, the null
  models, `by` groups and times (one panel each); default: the first of
  each (for times, `"overall"`).

- estimand:

  `"net"` (default) or `"pure"`.

- ncol:

  Number of columns of panels. Default: chosen by ggplot2.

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

- type:

  For a `must_surface_simulation`: `"power"` (default) or `"truth"`, as
  in
  [`plot.must_surface_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_surface_simulation.md).

- deviation:

  For a `must_surface_simulation`, the simulated deviations to draw, one
  panel each. Default: the first one that is not zero.

## Value

A ggplot object.

## Details

Rates are drawn with an interval of two Monte Carlo standard errors;
filled points are power (the null model does not hold) and open ones the
type I error, with the significance level as a brick red dashed line.
Power maps follow the sequential ramp of the palette, from brick red (no
power) to blue, with the isolines of 20%, 40% and 60% and, thicker, 80%.
The theme is
[`theme_must()`](https://pabloamadorc.github.io/must/reference/theme_must.md).

## See also

[`plot.must_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_simulation.md),
[`plot.must_surface_simulation()`](https://pabloamadorc.github.io/must/reference/plot.must_surface_simulation.md).

## Examples

``` r
jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
                    replicate = 1:5, stringsAsFactors = FALSE)
jars$jar <- seq_len(nrow(jars))
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar")
# (3 experiments per scenario only show the output; use 200 or more)
sim <- simulate_design(jars, design, control_mean = 10,
  effects = list(salinity = c(high = 0.6), warming = c(yes = 0.8)),
  family = "gamma", parameters = list(cv = 0.2), deviation = c(0, -0.2),
  null_models = c("MU", "AD"), families = list(gamma = stats::Gamma("log")),
  n_experiments = 3, seed = 1, quiet = TRUE)
ggplot2::autoplot(sim)

# \donttest{
# Power over two gradients, under two null models
tanks <- expand.grid(temperature = c(0, 2, 4, 6, 8),
                     copper = c(0, 5, 10, 20, 40), tank = 1:2)
gradients <- describe_design(tanks, c("temperature", "copper"),
  control = c(temperature = "0", copper = "0"))
surf_sim <- simulate_surfaces(tanks, gradients, control_mean = 100,
  effects = list(temperature = function(x) exp(-0.06 * x),
                 copper = function(x) exp(-0.02 * x)),
  family = "gamma", parameters = list(cv = 0.2), deviation = 0.15,
  null_models = c("AD", "MU"), families = list(gamma = stats::Gamma("log")),
  n_experiments = 10, seed = 1, quiet = TRUE)
ggplot2::autoplot(surf_sim, null_model = c("AD", "MU"))

# }
```
