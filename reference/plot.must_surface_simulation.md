# Draw the power of a simulated gradient design over its surface

Draws, for one scenario, null model and surface of a
[`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
simulation, the share of the experiments in which the interaction at
each point of the grid was detected: a map of power over the two
gradients (or of type I error, where the true interaction is zero), with
isolines and the observed combinations of levels.

## Usage

``` r
# S3 method for class 'must_surface_simulation'
plot(
  x,
  deviation = NULL,
  null_model = NULL,
  context = NULL,
  time = NULL,
  type = "power",
  main = NULL,
  palette = NULL,
  ...
)
```

## Arguments

- x:

  A `must_surface_simulation` object from
  [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md).

- deviation, null_model, context, time:

  The scenario and surface to draw. Defaults: the first deviation other
  than zero (or zero), the first null model and group, and `"overall"`
  (or the first time).

- type:

  `"power"` (default) for the share of experiments with the interaction
  detected at each point, or `"truth"` for the true interaction.

- main:

  Title. Default: the null model, deviation and surface.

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

Invisibly, the rows of `x$power` that were drawn.

## Details

The thick isoline marks 80% power.

## See also

[`autoplot.must_surface_simulation()`](https://pabloamadorc.github.io/must/reference/autoplot.must_simulation.md)
for the same maps with ggplot2, in panels.

## Examples

``` r
# \donttest{
jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
                    copper = c(0, 5, 10, 20, 40), jar = 1:2)
design <- describe_design(jars, c("temperature", "copper"),
  control = c(temperature = "0", copper = "0"))
sim <- simulate_surfaces(jars, design, control_mean = 100,
  effects = list(temperature = function(x) exp(-0.06 * x),
                 copper = function(x) exp(-0.02 * x)),
  family = "gamma", parameters = list(cv = 0.2), deviation = -0.15,
  null_models = "MU", families = list(gamma = stats::Gamma("log")),
  n_experiments = 10, seed = 1, quiet = TRUE)
plot(sim)

plot(sim, type = "truth")

# }
```
