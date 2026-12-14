# Estimate interactions over response surfaces

Estimates, at every point of a grid over the two stressor gradients, the
interaction under each null model, from the surfaces fitted by
[`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md).
The net deviation at a point with levels x1 and x2 (the default) comes
from the fitted means of the control (c1, c2), of each stressor alone
(x1, c2) and (c1, x2) and of their combination (x1, x2), with the
formulas of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
The local interaction (`type = "local"`, Madge Pimentel et al. 2025)
takes the point itself as the control and a small increase of each
stressor as its stress: it measures how the effect of each stressor
changes with the level of the other there, needs neither the control nor
each stressor alone, and is summarised by its average over the
observations. Intervals and tests are simultaneous over the surface, so
that the regions where an interaction is detected hold as a whole, and
each point gets the class of Piggott et al. (2015) and, with an
equivalence margin, a verdict.

## Usage

``` r
estimate_surfaces(
  fit,
  null_models = c("AD", "MU"),
  type = "net",
  n_grid = 40L,
  n_sim = 2000L,
  alpha = 0.05,
  margin = NULL,
  sensitivity = NULL,
  overall = TRUE,
  too_far = NULL,
  sam_shape = 3.2,
  seed = NULL
)
```

## Arguments

- fit:

  A `must_surface_fit` object from
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md).

- null_models:

  Null models: any of `"AD"`, `"MU"`, `"BL"`, `"DO"` and `"SAM"`, as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md);
  with `type = "local"`, `"AD"` and `"MU"` (see "Local interactions").
  Default `c("AD", "MU")`.

- type:

  `"net"` (default) for the net deviation of each combination from the
  null models, measured from the control, or `"local"` for the local
  interaction at each point (see "Local interactions"), which also suits
  designs without control units, such as a Latin hypercube. Which one
  answers the question is a scientific decision: the net deviation says
  how the combination differs from what the stressors alone predict, the
  local interaction how the effect of each stressor changes with the
  other.

- n_grid:

  Number of levels of each stressor in the grid, from its smallest to
  its largest observed level (for the net deviations, the control is
  added if it falls between). Default 40.

- n_sim:

  Number of draws from the approximate posterior distribution of the
  model coefficients. Default 2000.

- alpha:

  Level of the simultaneous tests: a point has a detected interaction
  when the simultaneous `1 - alpha` band excludes zero. Default 0.05.

- margin:

  `NULL` (default) or a positive equivalence margin for the relative
  deviation of the net deviations: a point is equivalent to the null
  model when the simultaneous `1 - 2 alpha` band of its relative
  deviation lies within `(-margin, margin)`. Local interactions have no
  relative scale and take no margin.

- sensitivity:

  `NULL` (default) or the names of responses whose increase means
  sensitivity (mortality, damage), as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):
  binomial responses are analysed through their complement (1 - p), and
  for others only AD is estimated.

- overall:

  If `TRUE` (default) and a `by` group has two or more sampling times
  after the baseline, adds the average over those times
  (`time = "overall"`).

- too_far:

  `NULL` (default) or a positive number: points of the grid farther than
  this from every observed combination of levels, with both gradients
  scaled to the unit interval (as in
  [`mgcv::exclude.too.far()`](https://rdrr.io/pkg/mgcv/man/exclude.too.far.html)),
  are left out (status `"outside"`), and, for the net deviations, so are
  the points whose control lines are. With `NULL`, the distance is the
  largest distance from a point of the grid inside the convex hull of
  the observed combinations to the nearest of them (and at least half
  the diagonal of the widest gaps between consecutive levels of each
  stressor): nothing is left out of the region that the design covers (a
  complete grid of combinations, a Latin hypercube), while regions
  beyond it (a corner that was not tested) are.

- sam_shape:

  Shape of the stress addition model, as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
  Default 3.2.

- seed:

  `NULL` (default) or a whole number. The draws use this seed through
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html);
  with `NULL`, a seed is drawn from the session's random number stream
  and stored in `settings$seed`.

## Value

An object of class `must_surfaces`, a list with:

- `grid`: one row per response, `by` group, sampling time, null model
  and grid point: `response`, `context` and the `by` columns, `time`
  (`NA` without sampling times, `"overall"` for the average), the two
  stressor columns, `null_model`, `scale`, `status` (`"ok"`, `"control"`
  on the lines where a stressor is at its control and the net deviation
  is zero, `"outside"`, `"not_estimable"` or `"not_applicable"`),
  `estimate`, `se`, `lower` and `upper` (the simultaneous band),
  `lower_pointwise` and `upper_pointwise`, `p_value` (pointwise) and
  `p_simultaneous`; for the net deviations, `relative` (the relative
  deviation), `single_a`, `single_b` and `combined` (the effects that
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  codes), `code_a`, `code_b`, `code_combined`, `code_interaction`,
  `class` and, with a `margin`, `verdict`; for the local interactions,
  `slope_a` and `slope_b` (the slope of each stressor at the point, on
  the scale of the null model), `code_a`, `code_b`, `code_interaction`
  and `class`.

- `surfaces`: one row per response, group, time and null model, with the
  number of points estimated (`n_points`), the simultaneous critical
  value (`critical`), `p_global` (the test that there is no interaction
  anywhere on the surface), the share of the surface with a detected
  interaction (`detected`, `detected_positive`, `detected_negative`),
  the share in each class (`share_AD`, `share_plusS`, `share_minusS`,
  `share_plusA`, `share_minusA`) and, with a `margin`, in each verdict,
  and the largest interaction (`max_estimate` and where it is), with
  `status` and `reason`. For the local interactions, also the average
  interaction over the observations (`average`, `average_se`,
  `average_lower`, `average_upper` and `average_p_value`: a `1 - alpha`
  interval and a two-sided p-value) and the number of observations
  averaged (`n_observations`).

- `fit`, `settings` (the arguments, with `type`, and the seed).

## Details

**Interaction at each point.** At a point (x1, x2) the four means of a
two-stressor contrast set are those of the surface at the control, at
each stressor alone along its gradient and at the combination: the
interaction is that of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
for that set (AD: the combined effect minus the sum of the single
effects; MU: the same on the log scale; BL and SAM: on the scale
relative to the control; DO: the combination compared with its strongest
stressor). Where one stressor is at its control the interaction is zero
(status `"control"`).

**Local interactions.** For two gradients, Madge Pimentel et al. (2025)
take the observed levels as the control and a small increase of each
stressor as its stress: the interaction of those four means, divided by
the product of the increases, tends to the cross derivative of the
surface, the rate at which the slope of each stressor changes with the
level of the other, on the response scale under AD and on the log scale
under MU. It is zero everywhere when the null model holds over the
surface, it needs neither the control nor each stressor alone, so that
it suits a Latin hypercube or any other design spread over the two
gradients, and it is in units of that scale per unit of each stressor.
It is computed by central differences with increases of 0.1% of the
observed range of each stressor (Madge Pimentel et al. use forward
increases of 0.01%; both approximate the same derivative), and the slope
of each stressor from the same four means; near the edges of the
observed ranges the four means stay within them. A negative local
interaction where both slopes are negative steepens the decline of each
stressor as the other increases: with the codes of the slopes as the
single effects, the classes of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
say so (`"-S"`), and a positive one there flattens it (`"-A"`). The
average of the local interactions at the observations (each combination
weighted by its number of observations; over the times, the average of
those of each time) is the summary that Madge Pimentel et al. recommend,
with its interval from the same draws. Bliss independence (BL) has the
same local interaction as MU. The dominance model (DO) has none: for two
gradients its estimate is the slope of the weaker stressor divided by
the increase of the other, so its size depends on the increase. Nor has
the stress addition model (SAM), whose general stress is not
differentiable at the reference.

Net deviations and local interactions answer different questions. Under
AD and MU, the net deviation of a combination is the local interaction
accumulated over the rectangle between the control and that combination:
a local interaction confined to high doses makes the net deviations of
all the combinations beyond them differ from zero, and a net deviation
can be detected where the local interaction is not.

**Simultaneous inference.** The coefficients are drawn from their
approximate posterior distribution (multivariate normal with the
covariance corrected for smoothing parameter uncertainty, Wood et al.
2016), and every quantity is computed at every point for every draw. For
each surface and null model, the simultaneous critical value is the
`1 - alpha` quantile, over the draws, of the largest standardized
deviation from the estimate across the points of the surface (Ruppert et
al. 2003; Simpson 2018), and the band is the estimate plus or minus that
value times the standard error. A point has a detected interaction when
the band excludes zero, and `p_simultaneous` is the share of the draws
whose largest standardized deviation exceeds that of the point: the
regions where an interaction is detected then hold jointly over the
surface, with a probability of about `alpha` of marking any point when
there is no interaction anywhere. Where an interaction exists, how
closely the bands follow the true surface depends on the penalty of the
interaction in
[`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md):
with its default, `interaction = "smooth"`, a detected region can extend
beyond the true one towards the controls (see "Interaction smooth"
there). Pointwise intervals and p-values are given as well, but tests at
hundreds of points mark false regions in about `alpha` of the surface.
The single and combined effects are tested in the same way (the single
effects over the levels of their stressor), and each point gets the
class of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
from those codes.

## Assumptions

- The surface is smooth: an interaction confined to a sharp region
  narrower than the spacing of the levels cannot be resolved, and a
  detected region may extend somewhat beyond an abrupt edge of the true
  one. How far the bands can be trusted also depends on how
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  penalizes the interaction (its `interaction` argument).

- With `interaction = "shrink"` in
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md),
  only the null model of the scale of the link (the multiplicative model
  for a log link, simple addition for an identity link) is tested
  without bias; for the others a warning says so (see "Interaction
  smooth" there).

- For the net deviations, the control lines (one stressor at its control
  along the gradient of the other) must be observed: the interaction at
  a point is measured against them. The local interactions do not use
  them.

- Local interactions are derivatives of a penalized smooth: where the
  true surface bends sharply, the smooth flattens them, and their bands
  contain the whole true surface less often than those of the net
  deviations. Under a null model other than the one of the scale of the
  link (simple addition with a log link), they also depend on how well
  the interaction smooth follows the curvature that the null model
  implies on that scale: in simulated Latin hypercubes of 40 units with
  strong effects, the simultaneous band marked a point where there was
  no interaction in 16% of the experiments. Their average over the
  observations is the more robust summary (2.5% there), and
  [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
  tells how a planned design behaves.

- Intervals are approximately Bayesian (Marra and Wood 2012) and
  conditional on the random effects at zero.

## References

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. [doi:10.1002/ece3.71959](https://doi.org/10.1002/ece3.71959)

Marra, G., & Wood, S. N. (2012). Coverage properties of confidence
intervals for generalized additive model components. *Scandinavian
Journal of Statistics*, 39(1), 53-74.
[doi:10.1111/j.1467-9469.2011.00760.x](https://doi.org/10.1111/j.1467-9469.2011.00760.x)

Piggott, J. J., Townsend, C. R., & Matthaei, C. D. (2015).
Reconceptualizing synergism and antagonism among multiple stressors.
*Ecology and Evolution*, 5(7), 1538-1547.
[doi:10.1002/ece3.1465](https://doi.org/10.1002/ece3.1465)

Ruppert, D., Wand, M. P., & Carroll, R. J. (2003). *Semiparametric
Regression*. Cambridge University Press.
[doi:10.1017/CBO9780511755453](https://doi.org/10.1017/CBO9780511755453)

Simpson, G. L. (2018). Modelling palaeoecological time series using
generalised additive models. *Frontiers in Ecology and Evolution*, 6,
149.
[doi:10.3389/fevo.2018.00149](https://doi.org/10.3389/fevo.2018.00149)

Wood, S. N., Pya, N., & Säfken, B. (2016). Smoothing parameter and model
selection for general smooth models. *Journal of the American
Statistical Association*, 111(516), 1548-1563.
[doi:10.1080/01621459.2016.1180986](https://doi.org/10.1080/01621459.2016.1180986)

## See also

[`plot.must_surfaces()`](https://pabloamadorc.github.io/must/reference/plot.must_surfaces.md)
to draw them.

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
surf <- estimate_surfaces(fit, null_models = c("AD", "MU"), n_grid = 20,
                          n_sim = 500, seed = 1)
surf
#> <must_surfaces> interactions over temperature x copper; 20 x 20 grid; simultaneous 95% bands from 500 draws (seed 1)
#> 
#>  response null_model p_global detected +S  -S +A -A   AD
#>   biomass         AD    0.627       0% 0%  0% 0% 0% 100%
#>   biomass         MU    0.002      26% 0% 26% 0% 0%  74%
#> detected: share of the surface where the simultaneous band excludes zero; +S to AD: shares in each class of classify_interactions().
plot(surf, null_model = "MU")


# Local interactions: how the effect of each stressor changes with the
# level of the other at each point, and their average over the jars
local <- estimate_surfaces(fit, null_models = "MU", type = "local", n_grid = 20,
                           n_sim = 500, seed = 1)
local$surfaces[, c("null_model", "p_global", "average", "average_lower",
                   "average_upper")]
#>   null_model   p_global      average average_lower average_upper
#> 1         MU 0.00998004 -0.002037835  -0.003189105 -0.0008629722
plot(local)
```
