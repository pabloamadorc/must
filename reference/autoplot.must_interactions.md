# Plot estimated interactions with ggplot2

The plots of
[`plot.must_interactions()`](https://pabloamadorc.github.io/must/reference/plot.must_interactions.md)
as ggplot objects, which can be modified, combined and saved with the
tools of ggplot2: call
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
or `autoplot()` with ggplot2 attached. Several responses (`response`)
are drawn as panels of one figure, as are the sets of
`type = "effects"`, `"models"` and `"time"`: one figure for a whole
experiment. The legends go at the bottom.

## Usage

``` r
# S3 method for class 'must_interactions'
autoplot(
  object,
  type = "effects",
  response = NULL,
  null_model = NULL,
  estimand = "net",
  time = NULL,
  set_id = NULL,
  context = NULL,
  scale = "model",
  classes = "auto",
  alpha = 0.05,
  labels = NULL,
  stressor_labels = NULL,
  label_style = "full",
  ncol = NULL,
  palette = NULL,
  ...
)
```

## Arguments

- object:

  A `must_interactions` object from
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

- type:

  What to draw: `"effects"` (default), `"interactions"`, `"models"` or
  `"time"`, as in
  [`plot.must_interactions()`](https://pabloamadorc.github.io/must/reference/plot.must_interactions.md).

- response:

  Names of the responses to plot, one panel (or column of panels) each.
  Default: the first one.

- null_model:

  Null model to plot, among those estimated. Default: the first one
  estimated (`type = "effects"` and `"time"` need the effects of the
  stressors alone, which the dominance model, `"DO"`, does not give, so
  they skip it). For `type = "models"`, the null models to compare, in
  the order given; default: all those estimated.

- estimand:

  `"net"` (default) or `"pure"` (sets of three or more stressors only).
  `type = "time"` draws net interactions.

- time:

  Sampling times to plot (as text, including `"overall"`). Default: all.
  `type = "time"` draws the numeric times and leaves out `"overall"`.

- set_id, context:

  Sets (`set_id`, as in the estimates) and `by` groups (`context`, as in
  the estimates, e.g. `"species=T. gravida"`) to plot. Default: all.

- scale:

  For `type = "interactions"`: `"model"` (default; the scale of the null
  model, on which the tests are done) or `"relative"` (observed minus
  expected, relative to the reference cell; comparable between null
  models).

- classes:

  How the class of each interaction is shown: `"auto"` (default) or
  `"codes"` (its code, `S+`, `S-`, `A+`, `A-` or `n.d.`, in the label,
  and with `type = "interactions"` its colour), or `"none"`.

- alpha:

  Significance level applied to the adjusted p-values (filled points)
  and passed to
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md).
  Default 0.05.

- labels:

  Optional named character vector with labels for the sets, named by
  `set_id` (for example `c(S01 = "High salinity + warming")`). Default:
  the levels of the stressors of each set.

- stressor_labels:

  Optional named character vector with the names to show for the
  stressors, named by stressor (for example
  `c(temperature = "Warming")`).

- label_style:

  How sets are labelled by default: `"full"` (default;
  `"salinity: high + warming: yes"`), `"short"` (stressor names cut to
  four letters) or `"levels"` (levels only: shorter, but ambiguous when
  stressors share level names).

- ncol:

  Number of columns of panels. Default: one for `type = "effects"` and
  `"interactions"`, chosen by ggplot2 for `"models"`. `type = "time"`
  draws a column per set and response.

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

The points are filled when the adjusted p-value is below `alpha` and
open otherwise; diamonds have no p-value, and triangles come from a
treatment combination with only zeros (no interval). With an equivalence
margin, the interactions of `type = "interactions"` and `"models"` show
their verdict instead (filled when a deviation is detected, square when
it lies within the margin), and the plots on the relative scale draw the
margin as a shaded band, as in
[`plot.must_interactions()`](https://pabloamadorc.github.io/must/reference/plot.must_interactions.md).
In `type = "effects"` the effects of the stressors alone are blue, the
expected combined effect grey, the observed one black and the
interaction orange, with the palette of the package (see
[`must_palette()`](https://pabloamadorc.github.io/must/reference/must_palette.md));
in `type = "interactions"` each interaction takes the colour of its
class, from brick red (negative synergism) to blue (positive synergism);
in `type = "models"` each null model keeps its colour; and in
`type = "time"` each stressor keeps its colour in every set. Rows
without an estimate are marked `NE`. The class of each interaction is in
the strip of its panel (`type = "effects"`) or after its label. With
several responses, each panel has its own axis for the estimates, since
the responses have their own units (relative deviations, in
`type = "models"` and with `scale = "relative"`, share one). The theme
is
[`theme_must()`](https://pabloamadorc.github.io/must/reference/theme_must.md).

## See also

[`plot.must_interactions()`](https://pabloamadorc.github.io/must/reference/plot.must_interactions.md)
for the same plots in base R.

## Examples

``` r
jars <- expand.grid(
  salinity = c("ambient", "high"),
  warming = c("no", "yes"),
  replicate = 1:5,
  stringsAsFactors = FALSE
)
jars$jar <- seq_len(nrow(jars))
mu <- 40 * ifelse(jars$salinity == "high", 0.5, 1) *
  ifelse(jars$warming == "yes", 0.5, 1)
# Biomass with the same residual variation in each treatment cell
deviation <- c(-1, -0.5, 0, 0.5, 1)[jars$replicate]
jars$algae <- mu + deviation
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar")
model <- stats::lm(algae ~ salinity * warming, data = jars)
est <- estimate_interactions(model, design, null_models = c("AD", "MU"),
  n_sim = 1000, seed = 1)
# Build a plot that can be customized before drawing it
p <- ggplot2::autoplot(est, null_model = "MU")
# \donttest{
p

# Both responses, under both null models
jars$snails <- (mu + deviation) / 4
fits <- fit_responses(jars, c("algae", "snails"), design,
  families = list(gaussian = stats::gaussian()), residual_checks = FALSE,
  seed = 1, quiet = TRUE)
est <- estimate_interactions(fits, null_models = c("AD", "MU"), n_sim = 1000, seed = 1)
ggplot2::autoplot(est, type = "models", response = c("algae", "snails"))

# }
```
