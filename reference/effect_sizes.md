# Interaction estimates for synthesis

Returns every interaction tested, detected or not, with its magnitude on
the scale common to all null models, its standard error and the
information needed to combine it with other studies: the effect sizes of
a meta-analysis of interactions, free of the selection by significance
that counts of interaction classes carry.

## Usage

``` r
effect_sizes(x, alpha = 0.05)
```

## Arguments

- x:

  A `must_interactions` object from
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

- alpha:

  Significance level of the tests, for `detected` and the intervals of
  the detected interactions. Default 0.05.

## Value

A data frame with one row per interaction (net and pure): `response`,
`context` and the `by` columns, `time`, `set_id`, `order`, `stressors`,
`levels`, `background`, `null_model`, `scale` and `estimand`; the
interaction on the scale of its null model (`estimate`, `se`, `lower`,
`upper`, `df`, `p_value`, `p_adjusted`); its relative deviation
(`relative`, `relative_se`, `relative_lower`, `relative_upper`,
`resolution`, `min_margin`; see
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md));
`min_units` (the fewest units in a cell of its set); with an equivalence
`margin`, `p_equivalence_adjusted` and `verdict` (see
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md));
`detected`; `yi` and `vi` (the relative deviation and its sampling
variance, `relative_se`^2, for meta-analysis software); and, for the
detected interactions, `fcr_level`, `fcr_lower` and `fcr_upper` (an
interval adjusted for the selection, see Details); `status`.

## Details

Syntheses that count synergies, antagonisms and additive interactions
across studies mix false detections, detections that exaggerate the true
deviation and deviations that the experiments could not detect, in
proportions that depend on the replication of each study (see
"Resolution and magnitude" in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)).
A meta-analysis of the magnitudes with their standard errors avoids
this, provided that every interaction is reported whatever its
significance (Burgess et al. 2022). `yi` and `vi` can be given to
meta-analysis software, such as
`metafor::rma(yi, vi, data = effect_sizes(est))`. The relative deviation
is the same quantity under every null model, (observed - expected) /
reference, so studies analysed with different null models can be
compared on it; the deviations of one study that share cells (such as
the control) are correlated, which a synthesis should take into account.

The intervals of the interactions that were detected are too narrow for
them as a group: interactions are detected because their estimates are
large. `fcr_lower` and `fcr_upper` widen them so that, on average, no
more than a share `alpha` of the intervals of the detected interactions
miss their true value (the false coverage-statement rate of Benjamini &
Yekutieli 2005): with R of m interactions detected in a family (those of
a response, null model and estimand, over which the p-values are
adjusted), each detected interaction gets an interval at the level 1 - R
\* alpha / m, computed as `relative` plus or minus the quantile of the t
distribution with its degrees of freedom times `relative_se`.

## References

Benjamini, Y., & Yekutieli, D. (2005). False discovery rate-adjusted
multiple confidence intervals for selected parameters. *Journal of the
American Statistical Association*, 100(469), 71–81.
[doi:10.1198/016214504000001907](https://doi.org/10.1198/016214504000001907)

Burgess, B. J., Jackson, M. C., & Murrell, D. J. (2022). Are experiment
sample sizes adequate to detect biologically important interactions
between multiple stressors? *Ecology and Evolution*, 12(9), e9289.
[doi:10.1002/ece3.9289](https://doi.org/10.1002/ece3.9289)

## See also

[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md),
[`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md),
[`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md).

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
est <- estimate_interactions(fits, null_models = c("AD", "MU"), n_sim = 2000, seed = 1)
effect_sizes(est)[, c("null_model", "relative", "relative_se", "resolution",
                      "yi", "vi")]
#>   null_model   relative relative_se resolution         yi          vi
#> 1         AD 0.26029963  0.03613400 0.07864777 0.26029963 0.001305666
#> 2         MU 0.08867817  0.02564057 0.05522484 0.08867817 0.000657439
```
