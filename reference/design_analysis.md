# Design analysis of estimated interactions

Tells, for each interaction, how likely an experiment like this one was
to detect a deviation of a plausible size, how much the deviations it
detects overestimate the true one and how often they have the wrong
sign: the power and the type M (magnitude) and type S (sign) errors of
Gelman & Carlin (2014), from the standard error of each relative
deviation.

## Usage

``` r
design_analysis(x, plausible = NULL, alpha = 0.05)
```

## Arguments

- x:

  A `must_interactions` object from
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

- plausible:

  The true relative deviation, (observed - expected) / reference,
  considered plausible: a positive number on the scale of `relative`
  (0.2 means 20% of the reference cell). Default: the equivalence
  `margin` of `x`, the smallest deviation that matters; there is no
  default without one. Take it from outside these data (earlier studies,
  a pilot, the smallest deviation of interest), never from the estimates
  themselves: with the estimate as the true value the analysis only
  restates the p-value (Gelman & Carlin 2014).

- alpha:

  Significance level of the tests. Default 0.05.

## Value

A data frame with one row per interaction tested: `response`, `context`
and the `by` columns, `time`, `set_id`, `order`, `stressors`, `levels`,
`background`, `null_model` and `estimand`, as in `x$estimates`;
`relative`, `relative_se`, `df` and `resolution`, from the estimates;
`detected` (adjusted p-value below `alpha`); `plausible`; `power` (the
probability of detecting a deviation of size `plausible`);
`exaggeration` (the expected ratio of the absolute detected deviation to
`plausible`, the type M error); `wrong_sign` (the share of the
detections with the sign opposite to the true deviation, the type S
error); and `low_power` (`power` below 0.5: detections from such a
design are likely to overstate the deviation). Rows without a standard
error (combinations with only zeros, interactions not estimable) have
`NA`.

## Details

A test is significant when the interval of the deviation excludes zero,
so the deviations that reach significance in an imprecise experiment are
those that happened to come out large: when the resolution of the
experiment (`resolution`, the half-width of the interval) is coarse
compared with the true deviation, the detected deviations exaggerate it,
and some have the wrong sign. The calculation treats the relative
deviation as an estimate that is unbiased for the true deviation `D`,
with a t distribution with the degrees of freedom of the interaction
(normal if they are infinite) and the scale `relative_se`: with \\c\\
the critical value at `alpha` and \\\lambda = D / se\\, the power is
\\P(T \> c - \lambda) + P(T \< -c - \lambda)\\, the share of detections
with the wrong sign is the second term divided by the power, and the
exaggeration is \\E(\|D + se\\T\|) / D\\ over the significant values of
\\T\\, computed exactly from the moments of the t distribution. The
tests of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
are done on the scale of each null model, so these are approximations
for them; for the design as a whole,
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
gives the same quantities from simulated experiments analysed with the
whole workflow.

A significant estimate from a design with low power tells the direction
of a deviation more reliably than its size. When `low_power` is `TRUE`
for a detected interaction, report its interval and resolution with it,
and read the point estimate as an overestimate.

## References

Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
type S (sign) and type M (magnitude) errors. *Perspectives on
Psychological Science*, 9(6), 641–651.
[doi:10.1177/1745691614551642](https://doi.org/10.1177/1745691614551642)

## See also

[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
(`resolution`, `min_margin` and the section "Resolution and magnitude"),
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md),
[`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md),
[`effect_sizes()`](https://pabloamadorc.github.io/must/reference/effect_sizes.md).

## Examples

``` r
jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
                    replicate = 1:4, stringsAsFactors = FALSE)
jars$jar <- seq_len(nrow(jars))
jars$algae <- c(40.2, 21.1, 26.0, 18.9, 38.1, 19.4, 24.2, 16.0,
                42.3, 22.8, 25.1, 17.7, 39.6, 20.3, 27.4, 15.2)
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar")
fits <- fit_responses(jars, "algae", design, families = list(gaussian = gaussian()),
  residual_checks = FALSE, seed = 1, quiet = TRUE)
est <- estimate_interactions(fits, null_models = c("AD", "MU"), margin = 0.2,
  n_sim = 2000, seed = 1)
# Power, exaggeration and sign errors for a deviation as large as the margin
design_analysis(est)[, c("null_model", "relative", "resolution", "power",
                         "exaggeration", "wrong_sign")]
#>   null_model   relative resolution     power exaggeration   wrong_sign
#> 1         AD 0.26029963 0.07864777 0.9971453     1.002024 2.732213e-06
#> 2         MU 0.08867817 0.05522484 0.9999440     1.000045 1.831993e-07
```
