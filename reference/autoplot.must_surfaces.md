# Draw interaction surfaces with ggplot2

The maps of
[`plot.must_surfaces()`](https://pabloamadorc.github.io/must/reference/plot.must_surfaces.md)
as ggplot objects: the interaction (or the relative deviation) over the
two gradients as a heat map with isolines, outlining the regions where
the simultaneous band excludes zero, or the class of every point.
Several responses, null models, `by` groups or sampling times are drawn
as panels of one figure; the legend goes at the bottom.

## Usage

``` r
# S3 method for class 'must_surfaces'
autoplot(
  object,
  type = "interaction",
  response = NULL,
  null_model = NULL,
  context = NULL,
  time = NULL,
  n_levels = 10L,
  points = TRUE,
  ncol = NULL,
  palette = NULL,
  ...
)
```

## Arguments

- object:

  A `must_surfaces` object from
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md).

- type:

  `"interaction"` (default) for the estimate, `"relative"` for the
  relative deviation (net deviations only), or `"class"` for the
  classes.

- response, null_model, context, time:

  What to draw, one panel per combination: names of responses and null
  models, `by` groups and sampling times (including `"overall"`).
  Default: the first of each (for times, `"overall"` if there are
  several). With `type = "interaction"`, the panels must share their
  scale: one response and null model (draw several with
  `type = "relative"`, net deviations only, or `type = "class"`).

- n_levels:

  Approximate number of isolines. Default 10.

- points:

  If `TRUE` (default), marks the observed combinations of levels.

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

## Value

A ggplot object.

## Details

The interaction follows the diverging ramp of the palette (with that of
the package, from brick red for negative values to blue for positive
ones through white at zero), symmetric around zero; the classes go from
blue (positive synergism) to brick red (negative synergism), with white
where no deviation was detected. Points of the grid outside the region
that the design covers are light grey, and the dots are the observed
combinations of levels. The theme is
[`theme_must()`](https://pabloamadorc.github.io/must/reference/theme_must.md).

## See also

[`plot.must_surfaces()`](https://pabloamadorc.github.io/must/reference/plot.must_surfaces.md)
for the same maps in base R.

## Examples

``` r
jars <- expand.grid(temperature = c(0, 2, 4, 6, 8), copper = c(0, 5, 10, 20, 40),
                    jar = 1:2)
mu <- 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
                  0.002 * jars$temperature * jars$copper)
jars$biomass <- stats::qgamma(c(0.3, 0.7)[jars$jar], shape = 25, scale = mu / 25)
design <- describe_design(jars, c("temperature", "copper"),
                          control = c(temperature = "0", copper = "0"))
fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
                    quiet = TRUE)
surf <- estimate_surfaces(fit, null_models = c("AD", "MU"), n_grid = 20, n_sim = 500,
                          seed = 1)
ggplot2::autoplot(surf, null_model = "MU")

# The classes under both null models, side by side
ggplot2::autoplot(surf, type = "class", null_model = c("AD", "MU"))
```
