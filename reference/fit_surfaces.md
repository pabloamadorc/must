# Fit response surfaces over two stressor gradients

Fits, for every response, a generalised additive model (GAM) with a
smooth surface over the levels of two numeric stressors, for designs in
which the stressors are applied along gradients (many levels, few or no
replicates per combination) rather than as a few levels in a factorial.
The surface is the sum of a smooth of each stressor and a smooth of
their interaction (`s(x1) + s(x2) + ti(x1, x2)` in mgcv), one per `by`
group and sampling time, and
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
then estimates the interaction under each null model at every point of
the surface.

## Usage

``` r
fit_surfaces(
  data,
  responses,
  design,
  families = NULL,
  trials = NULL,
  interaction = "smooth",
  k = NULL,
  adapt_k = TRUE,
  residual_checks = TRUE,
  n_sim_residuals = 500L,
  seed = NULL,
  quiet = FALSE
)
```

## Arguments

- data:

  A data frame with one row per observation and the columns of the
  design and the responses.

- responses:

  Names of the response columns (numeric).

- design:

  The output of
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  for `data`, with two stressors whose levels are numbers (doses,
  temperatures). The net deviations of
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  also need the control and observations along each stressor with the
  other at its control; its local interactions need neither (a Latin
  hypercube without control units will do). The `unit`, `groups`, `by`,
  `time` and a `baseline` common to both stressors are used; rows shared
  among `by` groups (`shared`) are not.

- families:

  `NULL` (default) to choose the candidate distributions from each
  response (see Details), or a named list of family objects (from stats
  or mgcv, such as
  [`stats::Gamma()`](https://rdrr.io/r/stats/family.html) or
  [`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html)) to fit to
  every response; the one with the lowest AIC is kept.

- trials:

  Named character vector giving, for binomial responses, the column with
  the number of trials (the response is then the number of successes),
  e.g. `c(survivors = "n_start")`.

- interaction:

  How the smooth of the interaction is penalized (a scientific choice:
  see "Interaction smooth"): `"smooth"` (default) towards its smoothest
  form, a product of linear trends of the two stressors, which finds
  interactions more often but can mark regions somewhat larger than the
  true ones; or `"shrink"` towards no interaction on the scale of the
  link, which keeps the detected regions within the true ones but misses
  more interactions, and suits only the null model of that scale (the
  multiplicative model with a log link, simple addition with an identity
  link).

- k:

  `NULL` (default) or a named list with the starting basis dimensions of
  the smooths: `s` for the smooth of each stressor (default 10) and `ti`
  for each margin of the interaction smooth (default 5), both reduced to
  the number of levels of the stressor when it has fewer (see "Basis
  dimensions").

- adapt_k:

  If `TRUE` (default), a smooth whose basis seems too small is given a
  larger one and the model refitted (see "Basis dimensions").

- residual_checks:

  If `TRUE` (default), simulation-based residual checks with the DHARMa
  package (uniformity, dispersion and zero inflation) decide which
  candidate distributions may be selected, as in
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).
  Needs DHARMa 0.5.1 or later.

- n_sim_residuals:

  Number of simulated data sets for the residual checks. Default 500.

- seed:

  `NULL` (default) or a whole number. The residual checks and the check
  of the basis dimensions simulate; they run with this seed through
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html),
  which restores the random number state of the session afterwards. With
  `NULL`, a seed is drawn from the session's random number stream;
  either way it is stored in `settings$seed`.

- quiet:

  If `FALSE` (default), a message reports the progress.

## Value

An object of class `must_surface_fit`, a list with `fits` (one element
per response with the selected `model` (an mgcv `gam`), its `family` and
`link`, `status` (`"ok"` or `"failed"`) and `reason`; `selection`, one
row per candidate distribution with `family`, `link`, `converged`,
`aic`, `p_uniformity`, `p_dispersion`, `p_zero_inflation`,
`n_tests_passed`, `residuals_ok`, `selected` and `message`;
`checks_passed` (`TRUE`, `FALSE` if no candidate passed all the residual
checks, or `NA` if they were not run or are not available for the
selected model) and `residual_checks` (the p-values of the selected
model); the `formula`, `n_obs`, `scale` (the dispersion) and `trials`;
`k` (the basis dimensions used), `k_raised` (the bases that were
enlarged) and `k_check` (the check of the basis dimensions of the final
model, from
[`mgcv::k.check()`](https://rdrr.io/pkg/mgcv/man/k.check.html))),
`design`, `data` and `settings` (the arguments, the seed and the
versions of must, R, mgcv and, with the residual checks, DHARMa).

## Details

**Model.** Each response is modelled as a smooth of each stressor plus a
smooth of their interaction, `s(x1) + s(x2) + ti(x1, x2)` (Wood 2017),
whose smoothing parameters are estimated by REML: with little evidence
of curvature or of an interaction they shrink to straight lines or a
plane. With sampling times, each time after the baseline has its own
surface (smooths by an ordered factor), the baseline times only their
mean, and the random intercepts of the units link the times; with `by`
groups, each group has its own surfaces. Random intercepts are added for
the units when a unit has several observations (subsamples or repeated
samplings) and for the `groups` that
[`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
marks as random.

**Interaction smooth.** The smoothing penalty of `ti(x1, x2)` pulls the
interaction towards a simple shape when the data give little evidence
against it. With `interaction = "smooth"` (the default; cubic regression
splines, mgcv's `"cr"` basis) that shape is a product of linear trends
of the two stressors, which the penalty leaves free; with `"shrink"`
(cubic regression splines with shrinkage, `"cs"`) it is no interaction
at all. The default prefers marking a region where an interaction may
not exist to missing one that does: it detects interactions more often,
but when the fit keeps only the product of linear trends its
simultaneous bands are too narrow (intervals of penalized smooths cover
the truth poorly when it is close to a plane; Marra and Wood 2012), and
a detected region can extend beyond the true one, towards the controls,
where the true interaction is small or zero. Read the edges of a
detected region as uncertain; when its exact extent matters, compare
with `"shrink"`, whose weak interactions shrink to zero and whose
detected regions stay within the true ones. In simulations of a 5 x 5
design with two replicates (gamma responses with a coefficient of
variation of 20%, 100 experiments per scenario), both kept the type I
error of the global test at or below 5%; `"smooth"` detected an
interaction of 15% of the control in 79% of the experiments and
`"shrink"` in 47%, but `"smooth"` marked points where the true
interaction was zero in 12% of the experiments with a weak interaction
confined to high doses, against none with `"shrink"`, and its
simultaneous bands contained the whole true surface in 72% to 96% of the
experiments (88% to 99% with `"shrink"`). Both penalties act on the
scale of the link, and no interaction on that scale is the null model of
the scale: the multiplicative model for a log link, simple addition for
an identity link, neither for a logit link. Under any other null model,
`"shrink"` pulls a weak or null interaction towards the deviation that
the null model of the scale implies: in the same design with a log link
and data with no interaction under simple addition, `"shrink"` found one
in 25% of the experiments when the effects were weak (each stressor
alone reducing the response by up to a third), against 4% with
`"smooth"` (with stronger effects, which the penalty cannot pull to
zero, 7% and 6%), and
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
warns when a null model does not match the scale. The local interactions
of
[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
are affected the most: in a Latin hypercube of 40 units, `"shrink"`
found an average local interaction in 32% of the experiments without one
under simple addition (6% with `"smooth"`), and under the multiplicative
model, with combinations up to 15% of the control below its expectation,
it found it in 16% (50% with `"smooth"`). Use
[`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
to compare them for a planned design.

**Default candidates.** Responses with `trials` are binomial (logit
link); when the Pearson dispersion of the binomial fit exceeds 1, the
quasi- binomial fit, which estimates it, is kept (mgcv has no
beta-binomial). Whole non-negative numbers are counts: Poisson and
negative binomial with the dispersion estimated
([`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html)), both with
log link, the Poisson kept only if the negative binomial fails, as in
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).
Continuous values: Gaussian and Gamma with log link if all values are
positive; Gaussian and Tweedie
([`mgcv::tw()`](https://rdrr.io/pkg/mgcv/man/Tweedie.html)) if there are
zeros; Gaussian otherwise.

**Selection.** Candidates whose fit fails or does not converge are
discarded. With `residual_checks = TRUE`, responses are simulated from
each fitted candidate (`n_sim_residuals` times, conditional on its
random effects) and passed to DHARMa (`createDHARMa()`) for its tests of
uniformity, dispersion and zero inflation; as in
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md),
a candidate passes when the three give p \>= 0.05, only those that pass
compete if any does, and otherwise those passing the most tests
(`checks_passed = FALSE`: inspect that model before using it). The
candidate with the lowest AIC is selected. Quasi-binomial models have no
likelihood to simulate from, so they cannot be checked.

**Basis dimensions.** `k` sets the largest flexibility of each smooth;
REML decides how much of it is used. A spline cannot have more basis
functions than distinct values, so each `k` is reduced to the number of
levels of its stressor (in every surface). With `adapt_k = TRUE`, after
the selection the bases are checked with
[`mgcv::k.check()`](https://rdrr.io/pkg/mgcv/man/k.check.html): a smooth
of the stressors whose k-index is below 1 with p \< 0.05 and whose
effective degrees of freedom exceed 80% of the most its basis allows (a
pattern left in the residuals by a smooth that uses almost all its
flexibility: mgcv's guidance,
[mgcv::choose.k](https://rdrr.io/pkg/mgcv/man/choose.k.html), notes that
the check matters as the effective degrees of freedom approach that
maximum, and that the remedy is to increase `k` and refit) gets its
basis doubled, up to the number of levels, and the model is refitted, up
to three times. `k_raised` lists what changed. A smooth flagged with
fewer degrees of freedom, or already at the number of levels, keeps its
basis, and [`print()`](https://rdrr.io/r/base/print.html) says so.

## References

Marra, G., & Wood, S. N. (2012). Coverage properties of confidence
intervals for generalized additive model components. *Scandinavian
Journal of Statistics*, 39(1), 53-74.
[doi:10.1111/j.1467-9469.2011.00760.x](https://doi.org/10.1111/j.1467-9469.2011.00760.x)

Wood, S. N. (2017). *Generalized Additive Models: An Introduction with
R* (2nd ed.). Chapman and Hall/CRC.
[doi:10.1201/9781315370279](https://doi.org/10.1201/9781315370279)

## See also

[`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
to estimate the interactions over the surfaces,
[`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
to plan a gradient design.

## Examples

``` r
# Two stressors along gradients of five levels, two jars per combination
jars <- expand.grid(temperature = c(0, 2, 4, 6, 8),
                    copper = c(0, 5, 10, 20, 40), jar = 1:2)
withr::with_seed(1, {
  jars$biomass <- stats::rgamma(nrow(jars), shape = 25,
    scale = 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
                      0.002 * jars$temperature * jars$copper) / 25)
})
design <- describe_design(jars, c("temperature", "copper"),
  control = c(temperature = "0", copper = "0"))
# The residual checks need DHARMa; they are off here only so that the
# example runs without it
fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, seed = 1,
                    quiet = TRUE)
fit
#> <must_surface_fit> 1 response; surfaces over temperature and copper
#> Interaction smooth penalized towards a product of linear trends (`interaction = "smooth"`)
#> Residual checks: not run; bases enlarged when too small; seed: 1
#>   biomass: gamma (log), 50 observations, deviance explained 89%
```
