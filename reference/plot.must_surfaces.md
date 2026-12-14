# Draw an interaction surface

Draws, for one response, null model and surface (`by` group and sampling
time), the interaction estimated by
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
over the two gradients (net deviations or local interactions) as a heat
map with isolines (contour lines of equal interaction), outlining the
regions where the simultaneous band excludes zero; or the class of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
at every point.

## Usage

``` r
# S3 method for class 'must_surfaces'
plot(
  x,
  type = "interaction",
  response = NULL,
  null_model = NULL,
  context = NULL,
  time = NULL,
  n_levels = 10L,
  points = TRUE,
  main = NULL,
  palette = NULL,
  ...
)
```

## Arguments

- x:

  A `must_surfaces` object from
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md).

- type:

  `"interaction"` (default) for the estimate, `"relative"` for the
  relative deviation (net deviations only), or `"class"` for the
  classes.

- response, null_model, context, time:

  The surface to draw. Defaults: the first of each in `x$surfaces`; for
  `time`, `"overall"` when there is an average over times.

- n_levels:

  Approximate number of isolines. Default 10.

- points:

  If `TRUE` (default), marks the observed combinations of levels.

- main:

  Title. Default: the response, null model and surface.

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

Invisibly, the rows of `x$grid` that were drawn.

## Details

With the palette of the package, negative interactions are brick red and
positive ones blue, on a scale symmetric about zero, and the thick line
encloses the points with a detected interaction (simultaneous band
excluding zero). In the class map, positive interactions are blue
(synergism) and teal (antagonism), negative ones brick red (synergism)
and orange (antagonism), and points without a detected deviation white.
Points outside the observed region are light grey.

## See also

[`autoplot.must_surfaces()`](https://pabloamadorc.github.io/must/reference/autoplot.must_surfaces.md)
for the same maps with ggplot2, in panels.

## Examples

``` r
jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
                    copper = c(0, 5, 10, 20, 40), jar = 1:2)
withr::with_seed(1, {
  jars$biomass <- stats::rgamma(nrow(jars), shape = 25,
    scale = 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
                      0.002 * jars$temperature * jars$copper) / 25)
})
design <- describe_design(jars, c("temperature", "copper"),
  control = c(temperature = "0", copper = "0"))
fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
                    quiet = TRUE)
surf <- estimate_surfaces(fit, null_models = "MU", n_grid = 20, n_sim = 500,
                          seed = 1)
plot(surf)

plot(surf, type = "class")
```
