# Estimate non-additive effects on community properties

Estimates the effects of the stressors, alone and combined, on two
properties of a community, the total abundance (or biomass) of its taxa
and their richness, and whether the combined effect deviates from four
null models: the compositional null model of Thompson et al. (2018),
which adds the effects of the stressors on each taxon and computes the
property of the community it predicts, its multiplicative version, and
the additive and multiplicative null models applied to the property
itself. The effects on each taxon come from the models that
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
fits to each one, generalised linear (mixed) models of the counts,
densities or biomasses of each population, as Szöcs and Schäfer (2015)
recommend for counts in ecotoxicology and as the multivariate
generalised linear models compared by Szöcs et al. (2015) do for the
communities of mesocosm experiments.

## Usage

``` r
estimate_community(
  fit,
  taxa = NULL,
  properties = c("abundance", "richness"),
  null_models = c("AD_taxa", "MU_taxa", "AD", "MU"),
  taxa_correlation = "residual",
  correction = "small_sample",
  n_sim = 10000L,
  level = 0.95,
  p_adjust = "BH",
  overall = TRUE,
  seed = NULL
)
```

## Arguments

- fit:

  A `must_fit` object from
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  with one response per taxon (counts, densities or biomasses; not
  proportions).

- taxa:

  `NULL` (default) to use every response of `fit`, or the names of the
  responses that make up the community (two or more). Every taxon needs
  a fitted model.

- properties:

  Properties of the community: one or both of `"abundance"` (the sum of
  the mean abundances of the taxa) and `"richness"` (the expected number
  of taxa found in a sample). Default both.

- null_models:

  One or more of `"AD_taxa"` (compositional, additive on each taxon),
  `"MU_taxa"` (compositional, multiplicative on each taxon), `"AD"`
  (additive on the property) and `"MU"` (multiplicative on the
  property). Default all four.

- taxa_correlation:

  How the estimates of different taxa are linked in the simulation:
  `"residual"` (default), through the correlation of their residuals
  shrunk towards zero (see Details), or `"none"` (independent taxa).

- correction:

  `"small_sample"` (default) or `"none"`, as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

- n_sim:

  Number of simulation draws (at least 100). Default 10000.

- level:

  Confidence level of the intervals. Default 0.95.

- p_adjust:

  Method of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  for the p-values, applied within each property, null model and
  component across sets and times (the averages over times apart).
  Default `"BH"`.

- overall:

  If `TRUE` (default), also estimates the average of each effect over
  the sampling times of each set.

- seed:

  `NULL` or a whole number for the simulation; the seed used is kept in
  `settings$seed`.

## Value

An object of class `must_community`, which inherits from
`must_interactions`: a list with

- `estimates`: a data frame with the columns of the estimates of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md),
  with one row per property (column `response`), contrast set, time,
  null model and component (`single`, `expected`, `combined` and
  `interaction`, estimand `"net"`). For the interactions, `observed` and
  `expected` are the property in the combination and the property
  expected there by the null model, and `relative` (with `relative_se`,
  `relative_lower`, `relative_upper`, `resolution` and `min_margin`)
  repeats the interaction, which is already relative to the reference;
  `df` is the smallest number of degrees of freedom among the taxa.
  Draws that are not finite (note `"nonfinite_draws_dropped"`) are left
  out up to 5% of them; with more, the row is `"not_estimable"`.

- `design`: the design of `fit`.

- `settings`: the options used, with `taxa`, `families` (family and link
  of each taxon), `inference`, `shrinkage` (the intensity applied to the
  correlation of the taxa, or `NA`), `seed` and `versions`.

- `diagnostics`: `correlation` (the correlation used between the taxa),
  `correlation_raw` (before shrinkage), `n_obs` and `n_units`
  (observations and experimental units used to estimate it), `richness`
  (`""` or why richness is not defined) and `failed_responses` (empty:
  every taxon has a fitted model).

## Details

**Properties.** In a treatment combination (at a sampling time), let
\\x_i\\ be the mean of taxon \\i\\ given by its model (with the random
effects at zero; zero in a combination where the taxon had only zeros,
whose mean is fixed at the boundary by
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)).
The total abundance is \\R = \sum_i x_i\\. The richness is the expected
number of taxa found in a sample, \\R = \sum_i P(Y_i \> 0 \mid x_i)\\,
with the probability of absence of the distribution fitted to each taxon
and the dispersion fitted for that combination: Poisson, negative
binomial (NB1 or NB2) or Tweedie. Richness is not defined when some
taxon was fitted with a distribution without zeros (Gaussian, Gamma,
lognormal).

**Effects and null models.** The effects of each stressor alone
(`component = "single"`) and of their combination (`"combined"`) are the
relative changes of the property from the reference cell, \\\Delta R = R
/ R_0 - 1\\ (Thompson et al. 2018, eq. 2). The null models expect for
the combination (`"expected"`), from the cells of the stressors alone:

- `"AD_taxa"`: the community predicted by adding the effects of the
  stressors on each taxon, \\\hat{x}\_i = \max(0, x\_{i0} + \sum_j
  (x\_{ij} - x\_{i0}))\\ (eq. 3), with its property relative to the
  reference.

- `"MU_taxa"`: the same with multiplicative effects on each taxon,
  \\\hat{x}\_i = x\_{i0} \prod_j x\_{ij} / x\_{i0}\\, a model that
  Thompson et al. (2018) suggest for species whose responses multiply.
  It is not defined when a taxon with only zeros in the reference cell
  appears with some stressor alone; a taxon absent from the reference
  cell and from every stressor alone is expected to be absent.

- `"AD"`: \\\Delta\hat{R} = \max(-1, \sum_j \Delta R_j)\\ (eq. 4,
  limited to the loss of the whole property, as Thompson et al. did).

- `"MU"`: \\\Delta\hat{R} = \prod_j (1 + \Delta R_j) - 1\\ (eq. 5).

The interaction is the observed minus the expected combined effect,
\\\Delta R_c - \Delta\hat{R}\_c\\, on the same scale
(`scale = "response / control"`): positive when the combination keeps
more of the property than the null model expects. Thompson et al. (2018)
measured the error of a prediction as \\\|\Delta R_c\| -
\|\Delta\hat{R}\_c\|\\, which can be computed from the rows `combined`
and `expected`. The interactions can be classified with
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
and the null models compared with
[`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md).

**Uncertainty.** The intervals and p-values come from Krinsky-Robb
simulation: draws of the fixed effects of each taxon's model (a
multivariate t with the degrees of freedom of that model with
`correction = "small_sample"`, as in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)),
from which the means of the taxa, the properties and their effects are
computed draw by draw. Taxa that vary together, such as taxa that are
all more abundant in some units, have correlated estimates, and that
correlation changes the uncertainty of their total. With
`taxa_correlation = "residual"` the draws of the taxa are linked by a
Gaussian copula with the correlation of their residuals: the deviations
of their values from the mean of their treatment combination at each
time, standardised within that combination. The correlation is shrunk
towards zero with the intensity of Schäfer and Strimmer (2005), whose
variances of the correlations are computed from the sums of the products
of the residuals within each experimental unit, so that the repeated
observations of a unit are not taken as independent. The dispersion
parameters (and the power of the Tweedie) are fixed at their estimates.
The intervals are percentile intervals of the draws, and the p-values
twice the smaller proportion of draws on either side of zero. The
expected combined effect has an interval but is not tested.

**Richness under `"AD_taxa"`.** A taxon whose expected mean is close to
zero, compared with its uncertainty, is expected to persist in some
draws and to be eliminated in others, and its expected presence jumps
between zero and nearly one. The expected richness is then biased, and
in simulated experiments with four units per combination its tests
rejected true null models in about one experiment in ten (up to one in
five) at the 5% level. When the sum of the effects of the stressors on
some taxon is below zero in 20% to 80% of the draws, the expected
richness and its interaction under `"AD_taxa"` are therefore not
estimated (`status = "not_estimable"`, with the taxa in `reason`); in
the other experiments the tests kept their nominal error. With few units
per combination and rare taxa this is frequent. The total abundance, the
multiplicative compositional model and the null models of the property
are not affected.

**Limits.** The compositional additive model fails when a stressor that
favours a taxon is combined with one that eliminates it alone: the
expected effect of the latter cannot exceed the abundance of the taxon
in the reference cell, while that of the former has no limit, so the
loss of the taxon is not expected (Thompson et al. 2018, Fig. 3). The
null models of the property ignore which taxa each stressor affects:
taxa lost to either stressor are counted twice, taxa that survive each
stressor alone but not both are missed, and opposite effects on the same
taxa are mixed, so that additive effects on every taxon can appear as
interactions (Thompson et al. 2018, Fig. 1). Properties that aggregate
the community detect fewer effects than analyses of all its taxa: in
eleven mesocosm studies, tests of the total abundance, the richness and
a diversity index missed about half of the effects that principal
response curves detected (Szöcs et al. 2015);
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
gives the effects on each taxon. The copula only links the taxa through
the correlation of their residuals, shrunk towards zero: in simulated
experiments whose taxa varied strongly together, it halved the false
deviations of the total abundance (8% instead of 16% at the 5% level)
but its intervals still covered the true combined effect less often than
they should (82% instead of 95%). The uncertainty of the dispersion
parameters is not propagated.

**What a deviation means.** A deviation of a community property
describes the net outcome at the doses and times tested. It can come
from direct mortality, reproduction, release from predation or
competition among the taxa: the compositional null models remove the
artefacts of adding up the taxa first (Thompson et al. 2018), but they
do not tell these processes apart, and neither does the correlation of
the draws among taxa, which only represents the uncertainty better.
Attributing a deviation to an interaction of the stressors within
organisms needs other evidence, such as the responses of the taxa
([`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md))
or experiments on the processes themselves.

## References

Thompson, P. L., MacLennan, M. M. & Vinebrooke, R. D. (2018). An
improved null model for assessing the net effects of multiple stressors
on communities. *Global Change Biology*, 24, 517–525.
[doi:10.1111/gcb.13852](https://doi.org/10.1111/gcb.13852)

Szöcs, E. & Schäfer, R. B. (2015). Ecotoxicology is not normal: a
comparison of statistical approaches for analysis of count and
proportion data in ecotoxicology. *Environmental Science and Pollution
Research*, 22, 13990–13999.
[doi:10.1007/s11356-015-4579-3](https://doi.org/10.1007/s11356-015-4579-3)

Szöcs, E., Van den Brink, P. J., Lagadic, L., Caquet, T., Roucaute, M.,
Auber, A., Bayona, Y., Liess, M., Ebke, P., Ippolito, A., ter Braak, C.
J. F., Brock, T. C. M. & Schäfer, R. B. (2015). Analysing
chemical-induced changes in macroinvertebrate communities in aquatic
mesocosm experiments: a comparison of methods. *Ecotoxicology*, 24,
760–769.
[doi:10.1007/s10646-015-1421-0](https://doi.org/10.1007/s10646-015-1421-0)

Schäfer, J. & Strimmer, K. (2005). A shrinkage approach to large-scale
covariance matrix estimation and implications for functional genomics.
*Statistical Applications in Genetics and Molecular Biology*, 4, 32.
[doi:10.2202/1544-6115.1175](https://doi.org/10.2202/1544-6115.1175)

## See also

[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
for the effects on each taxon,
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md),
[`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md).

## Examples

``` r
# \donttest{
# Mesocosms without the herbicide, sampled one and two weeks after the
# insecticide was applied
zoo <- polazzo_zooplankton[polazzo_zooplankton$herbicide == "absent" &
  polazzo_zooplankton$day %in% c(7, 14), ]
design <- describe_design(zoo, c("insecticide", "nutrients"),
  control = c(insecticide = "absent", nutrients = "ambient"),
  unit = "mesocosm", time = "day")
# One model per taxon: Tweedie models of the densities give the
# probability that a taxon is absent from a sample
fits <- fit_responses(zoo, c("daphnia", "simocephalus", "cyclopoida", "nauplii"),
  design, families = list(tweedie = glmmTMB::tweedie()),
  residual_checks = FALSE, seed = 1, quiet = TRUE)
community <- estimate_community(fits, n_sim = 2000, seed = 1)
community
#> <must_community> 4 taxa; properties: abundance, richness; null models: AD_taxa, MU_taxa, AD, MU
#> Inference: Krinsky-Robb simulation (2000 draws), small-sample correction (REML, t); 95% intervals; p-values adjusted with BH; seed 1
#> Taxa: independent (their residual correlation was shrunk to zero)
#> Null models: AD_taxa = additive on each taxon (Thompson et al. 2018); MU_taxa = multiplicative on each taxon; AD = additive on the property; MU = multiplicative on the property
#> Scale: relative changes of the property from the reference cell
#> Interactions (24 rows, first 12 shown):
#>   property    time                                combination   model observed
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added AD_taxa     83.1
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added MU_taxa     83.1
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added      AD     83.1
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added      MU     83.1
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added AD_taxa     71.3
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added MU_taxa     71.3
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added      AD     71.3
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added      MU     71.3
#>  abundance overall insecticide=chlorpyrifos + nutrients=added AD_taxa       NA
#>  abundance overall insecticide=chlorpyrifos + nutrients=added MU_taxa       NA
#>  abundance overall insecticide=chlorpyrifos + nutrients=added      AD       NA
#>  abundance overall insecticide=chlorpyrifos + nutrients=added      MU       NA
#>  expected estimate  lower  upper p_adj status
#>       486   -2.550 -11.20 0.0235 0.110     ok
#>       338   -1.610 -19.20 0.1630 0.170     ok
#>       486   -2.550 -11.20 0.1100 0.150     ok
#>       389   -1.940 -20.10 0.1810 0.180     ok
#>       346   -1.250  -6.75 0.3350 0.150     ok
#>       141   -0.318  -5.60 0.7960 0.420     ok
#>       346   -1.250  -6.75 0.4100 0.210     ok
#>       283   -0.961 -10.60 0.4830 0.180     ok
#>        NA   -1.900  -8.22 0.0111 0.053     ok
#>        NA   -0.967 -12.40 0.2610 0.120     ok
#>        NA   -1.900  -8.18 0.1440 0.074     ok
#>        NA   -1.450 -14.20 0.1910 0.088     ok
#> 
#> Net deviations (22 rows, first 12 shown): class at alpha = 0.05
#> (classify_interactions()), share of the draws with that class (support),
#> relative deviation (observed - expected) / reference [95% interval],
#> resolution (half-width of the interval) and conclusion:
#>   property    time                                combination   model class
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added AD_taxa    AD
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added MU_taxa    AD
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added      AD    AD
#>  abundance       7 insecticide=chlorpyrifos + nutrients=added      MU    AD
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added AD_taxa    AD
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added MU_taxa    AD
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added      AD    AD
#>  abundance      14 insecticide=chlorpyrifos + nutrients=added      MU    AD
#>  abundance overall insecticide=chlorpyrifos + nutrients=added AD_taxa    AD
#>  abundance overall insecticide=chlorpyrifos + nutrients=added MU_taxa    AD
#>  abundance overall insecticide=chlorpyrifos + nutrients=added      AD    AD
#>  abundance overall insecticide=chlorpyrifos + nutrients=added      MU    AD
#>  support           relative resolution   conclusion
#>           -2.5 [-11, 0.023]        5.6 inconclusive
#>            -1.6 [-19, 0.16]        9.7 inconclusive
#>            -2.5 [-11, 0.11]        5.7 inconclusive
#>            -1.9 [-20, 0.18]         10 inconclusive
#>           -1.2 [-6.8, 0.34]        3.5 inconclusive
#>           -0.32 [-5.6, 0.8]        3.2 inconclusive
#>           -1.2 [-6.8, 0.41]        3.6 inconclusive
#>           -0.96 [-11, 0.48]        5.5 inconclusive
#>          -1.9 [-8.2, 0.011]        4.1 inconclusive
#>           -0.97 [-12, 0.26]        6.3 inconclusive
#>           -1.9 [-8.2, 0.14]        4.2 inconclusive
#>            -1.4 [-14, 0.19]        7.2 inconclusive
classify_interactions(community)[, c("response", "time", "null_model", "class")]
#>     response    time null_model class
#> 1  abundance       7    AD_taxa    AD
#> 2  abundance       7    MU_taxa    AD
#> 3  abundance       7         AD    AD
#> 4  abundance       7         MU    AD
#> 5  abundance      14    AD_taxa    AD
#> 6  abundance      14    MU_taxa    AD
#> 7  abundance      14         AD    AD
#> 8  abundance      14         MU    AD
#> 9  abundance overall    AD_taxa    AD
#> 10 abundance overall    MU_taxa    AD
#> 11 abundance overall         AD    AD
#> 12 abundance overall         MU    AD
#> 13  richness       7    AD_taxa  <NA>
#> 14  richness       7    MU_taxa    AD
#> 15  richness       7         AD    AD
#> 16  richness       7         MU    AD
#> 17  richness      14    AD_taxa    AD
#> 18  richness      14    MU_taxa    +S
#> 19  richness      14         AD    AD
#> 20  richness      14         MU    AD
#> 21  richness overall    AD_taxa  <NA>
#> 22  richness overall    MU_taxa    +S
#> 23  richness overall         AD    AD
#> 24  richness overall         MU    AD
# }
```
