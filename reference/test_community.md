# Test the interactions of a community with multivariate GLMs

Tests whether the stressors of each contrast set interact on a community
as a whole, under a null model applied to every taxon: the
multiplicative null model (`"MU"`, Madge Pimentel et al. 2025) or the
additive one, truncated at zero where the stressors eliminate the taxon
(`"AD_taxa"`, Thompson et al. 2018). Each taxon gets a generalised
linear model with and without the interaction: without it, the effects
of the stressors add up on the log scale (a log link, MU) or on the
response (an identity link, AD). The test of the community is the sum of
the statistics of all taxa, with a p-value from resampling whole
experimental units under the null model. This is the approach of
multivariate generalised linear models (package mvabund) that Szöcs et
al. (2015) proposed for mesocosm experiments, applied to the
interaction.

## Usage

``` r
test_community(
  data,
  taxa,
  design,
  family = "negative.binomial",
  null_models = "MU",
  effort = NULL,
  resampling = "pit.trap",
  n_boot = 999L,
  overall = TRUE,
  p_adjust = "BH",
  seed = NULL,
  quiet = FALSE
)
```

## Arguments

- data:

  A data frame with one row per sample: the design columns and one
  column per taxon with its counts, densities or biomass.

- taxa:

  Names of the columns of `data` with the taxa.

- design:

  The design, from
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  on `data`.

- family:

  Distribution of each taxon: `"negative.binomial"` (default) or
  `"poisson"` for counts (fitted with
  [`mvabund::manyglm()`](https://rdrr.io/pkg/mvabund/man/manyglm.html)
  under MU); or `"tweedie"` for amounts that are not counts, with zeros
  and positive values, such as densities or biomass (see "Counts,
  densities and biomass").

- null_models:

  One or both of `"MU"` (default; multiplicative on each taxon) and
  `"AD_taxa"` (additive on each taxon, truncated at zero; see "Additive
  null model").

- effort:

  `NULL` (default) or the column of `data` with the sampling effort of
  each sample (volume of water, area, fields counted), or one such
  column per taxon, in the order of `taxa`. The models then describe the
  density, the count divided by the effort, through an offset
  `log(effort)`, and the deviations are those of the densities. Efforts
  must be positive.

- resampling:

  How the p-values are computed, always resampling whole experimental
  units under the null model: `"pit.trap"` (default; the bootstrap of
  probability integral transform residuals, Warton et al. 2017),
  `"perm.resid"` (permutation of residuals) or `"montecarlo"`
  (parametric bootstrap), the methods of
  [`mvabund::anova.manyglm()`](https://rdrr.io/pkg/mvabund/man/anova.manyglm.html).
  With `family = "tweedie"` or `"AD_taxa"` only `"pit.trap"` is
  available.

- n_boot:

  Number of resamples (at least 99). Default 999.

- overall:

  If `TRUE` (default) and there are several sampling times, also tests
  the interactions of all times together.

- p_adjust:

  Method of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  for the tests of the community, applied across sets and times within
  each null model (the tests of all times apart). Default `"BH"`.

- seed:

  `NULL` or a whole number for the resampling; the seed used is kept in
  `settings$seed`.

- quiet:

  If `FALSE` (default), reports each set as it is tested.

## Value

An object of class `must_community_test`, a list with

- `tests`: one row per contrast set, time (`time = "overall"` for all
  times together) and null model, with the columns of the set (as in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)),
  `null_model`, `n_taxa`, `statistic` (sum of the statistics of the
  taxa), `df`, `p_value`, `p_adjusted`, `status` (`"ok"` or
  `"not_estimable"`), `reason` and `note` (warnings of the fits, if
  any).

- `taxa`: one row per test and taxon used: `set_id`, `time`, `taxon`,
  `null_model`, `scale` (`"log(response)"` under MU, `"response"` under
  AD_taxa), `estimate`, `statistic` and `p_adjusted`.

- `design`, `settings` (the options, with the statistic of each null
  model, the seed and the versions) and `diagnostics`: `excluded` (the
  taxa left out of each test, with the null model and the reason), with
  `family = "tweedie"`, `power` (the power of each taxon, `NA` when it
  could not be estimated, and the warnings of its fit) and, for counts
  under AD_taxa, `size` (the size of the negative binomial of each
  taxon).

## Details

**Models.** For each contrast set identifiable by
[`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
and each sampling time (except those in `baseline`), the test uses the
samples of the reference cell, of each stressor of the set alone and of
their full combination. The null model has one effect for each stressor
(`Y ~ s1 + ... + sm`, with `sj` marking the samples where stressor `j`
is applied): with the log link the effects add up on the log scale, so
the mean of the combination is the product of the mean of the reference
and the ratios of the stressors alone, the multiplicative null model of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
The full model has one mean per cell (`Y ~ cell`), and the difference
between both, one degree of freedom, is the net interaction under MU.
With all times together the models are `Y ~ time * (s1 + ... + sm)` and
`Y ~ time * cell`, with one interaction per time.

**Additive null model.** Under `"AD_taxa"` the mean of the combination
is the mean of the reference plus the differences of the stressors
alone, the additive null model on the response scale (an identity link),
with the means kept non-negative. Where that sum is zero or less, the
stressors are expected to eliminate the taxon, as in the compositional
null model of Thompson et al. (2018, eq. 3) that
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
uses: when the combination has none of it, the null model fits it (no
deviation); otherwise the null model is fitted at the boundary of a zero
mean for the combination. For a single response,
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
with `inference = "resampling"` tests AD without truncation, so that an
eliminated response counts as a deviation (flooring; Madge Pimentel et
al. 2025). The models are fitted by maximum likelihood with the size of
each negative binomial (estimated once per taxon, with one mean per
treatment combination and time, from all the samples of the tests) or
the power of each Tweedie fixed; the statistic of each taxon is, as with
Tweedie models, the drop in deviance divided by the dispersion estimated
from the null model, `df0 * (D0 - D1) / D0` (with the size fixed, a
likelihood ratio rejected true null models too often), and the p-values
come from the PIT-trap of whole units (mvabund only fits log links). The
estimate of each taxon is its net interaction under AD_taxa on the
response scale, \\\mu_c - \max(0, \mu_0 + \sum_j (\mu_j - \mu_0))\\.

**Test of the community.** The statistic is the sum over taxa of the
statistics of the interaction (the taxa are assumed independent in the
statistic). Its p-value comes from resampling whole experimental units
under the null model, so that the correlation between the taxa of a
unit, and between the samples of a unit over time, is kept. Szöcs et al.
(2015) tested the community response of mesocosms this way, with
negative binomial models and permutations; `resampling = "perm.resid"`
permutes the residuals of whole units. With counts, both models are
fitted with
[`mvabund::manyglm()`](https://rdrr.io/pkg/mvabund/man/manyglm.html) and
tested with
[`mvabund::anova.manyglm()`](https://rdrr.io/pkg/mvabund/man/anova.manyglm.html)
(likelihood-ratio statistics, `cor.type = "I"`, `block` the units).

**Counts, densities and biomass.** Densities computed from counts
(individuals per litre, cells per millilitre) are best tested from the
counts, with the amount that converts them (volume of the sample, of the
subsample or of the chamber counted) as `effort`: the counts carry the
information on their variance that the densities lose. When the counts
are not available, or the response is not a count (biomass, biovolume),
`family = "tweedie"` models each taxon with a Tweedie distribution of
power between 1 and 2, a Poisson sum of gamma amounts that has zeros and
positive values, as
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
can. The power of each taxon is estimated once by maximum likelihood
with glmmTMB, from a model with one mean per treatment combination and
time fitted to all the samples of the tests (without the combinations
and times where the taxon is absent, whose mean is zero), and kept
fixed. Each test fits the null model with
[`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html) and the full
model by its closed form. The statistic of a taxon is the drop in
deviance divided by the dispersion of the null model estimated from its
deviance, `df0 * (D0 - D1) / D0`, which does not depend on the unit of
the taxon and is at most `df0`, the residual degrees of freedom of the
null model. The p-values come from the PIT-trap of whole units, as in
mvabund: the probability integral transform residuals of the null models
of all taxa of a unit are resampled together and transformed back with
the Tweedie quantile function, computed with the series of the compound
Poisson-gamma distribution (Dunn & Smyth 2005).

**Calibration.** In simulated experiments with four units per
combination and eight taxa that followed MU, with or without a factor of
each unit shared by all its taxa, the tests rejected the null model, at
the 5% level, in 2–4% of the experiments with counts and `"pit.trap"`
(also with an effort that varied between samples), in 4–5% with
`"perm.resid"` and in 1–4% with Tweedie densities. When the combination
left two of the eight taxa at 30% of what MU expects, the tests detected
it in 30% of the experiments with negative binomial counts and in 61%
with Tweedie densities (less variable, in that simulation, than the
counts). Under `"AD_taxa"`, with six taxa that followed the additive
model truncated at zero (two of them eliminated by the sum of the
effects), the tests rejected it in 3–4% of the experiments with negative
binomial counts and in 5–6% with Tweedie densities; when the combination
left two taxa at 30% of what AD expects, they detected it in 13% and 27%
of the experiments.

**Taxa.** Each test uses the taxa found in its samples (`n_taxa`). For
each, `taxa` gives its statistic, its p-value adjusted for testing every
taxon with mvabund's step-down resampling procedure (which controls the
family-wise error rate within the test) and, under MU, its net
interaction on the log scale, as in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):
\\\log\mu_c - \sum_j \log\mu_j + (m - 1)\log\mu_0\\, from the means of
the full model (densities with `effort`): positive when the combination
has more than MU expects (`NA` when some cell has none; with all times,
the average of the times).

**Limits.** The models are generalised linear models without random
effects, with the same distribution for every taxon (not the one that
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
would choose for each). Sets with a stressor applied to whole groups of
units (`groups` of
[`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md))
are not tested, because the groups, not the units, are then the
replicates. Only MU and AD_taxa are tested: they are the null models
that a GLM can express (a log and an identity link); dominance and the
others are not. Only the net interaction of the stressors of a set is
tested. Unlike the properties of
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md),
the test says whether the community deviates, through any of its taxa,
not how a property changes.

## References

Dunn, P. K. & Smyth, G. K. (2005). Series evaluation of Tweedie
exponential dispersion model densities. *Statistics and Computing*, 15,
267–280.
[doi:10.1007/s11222-005-4070-y](https://doi.org/10.1007/s11222-005-4070-y)

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. [doi:10.1002/ece3.71959](https://doi.org/10.1002/ece3.71959)

Szöcs, E., Van den Brink, P. J., Lagadic, L., Caquet, T., Roucaute, M.,
Auber, A., Bayona, Y., Liess, M., Ebke, P., Ippolito, A., ter Braak, C.
J. F., Brock, T. C. M. & Schäfer, R. B. (2015). Analysing
chemical-induced changes in macroinvertebrate communities in aquatic
mesocosm experiments: a comparison of methods. *Ecotoxicology*, 24,
760–769.
[doi:10.1007/s10646-015-1421-0](https://doi.org/10.1007/s10646-015-1421-0)

Thompson, P. L., MacLennan, M. M. & Vinebrooke, R. D. (2018). An
improved null model for assessing the net effects of multiple stressors
on communities. *Global Change Biology*, 24, 517–525.
[doi:10.1111/gcb.13852](https://doi.org/10.1111/gcb.13852)

Wang, Y., Naumann, U., Eddelbuettel, D., Wilshire, J. & Warton, D.
mvabund: Statistical Methods for Analysing Multivariate Abundance Data.
R package. <https://CRAN.R-project.org/package=mvabund>

Warton, D. I., Thibaut, L. & Wang, Y. A. (2017). The PIT-trap—A
"model-free" bootstrap procedure for inference about regression models
with discrete, multivariate responses. *PLoS ONE*, 12(7), e0181790.
[doi:10.1371/journal.pone.0181790](https://doi.org/10.1371/journal.pone.0181790)

## See also

[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
for the effects on the total abundance and the richness,
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
for each taxon on its own.

## Examples

``` r
# \donttest{
macro <- polazzo_macroinvertebrates[polazzo_macroinvertebrates$day == 15 &
  polazzo_macroinvertebrates$herbicide == "absent", ]
design <- describe_design(macro, c("insecticide", "nutrients"),
  control = c(insecticide = "absent", nutrients = "ambient"), unit = "mesocosm")
taxa <- c("chironomini", "orthocladiinae", "physella_acuta", "cloeon", "hydrobiidae",
  "lumbriculidae")
community <- test_community(macro, taxa, design, n_boot = 199, seed = 1)
#> Testing set S01: insecticide x nutrients
community
#> <must_community_test> 6 taxa; null model tested on every taxon: multiplicative (MU)
#> Models: negative.binomial GLM for each taxon (log link for MU); pit.trap resampling of whole units (199); p-values adjusted with BH; seed 1
#> Statistic: MU, sum of likelihood-ratio statistics
#> Tests of the community (1 rows):
#>                                 combination n_taxa statistic df p_adj
#>  insecticide=chlorpyrifos + nutrients=added      6      8.56  1  0.34
#>  taxa_deviating status
#>               0     ok
#> taxa_deviating: taxa whose adjusted p-value (within the test) is below 0.05; see `$taxa`.
community$taxa
#>   set_id time          taxon null_model         scale    estimate     statistic
#> 1    S01 <NA>    chironomini         MU log(response)  0.86012490  5.311814e+00
#> 2    S01 <NA> orthocladiinae         MU log(response)  0.75764885  1.224869e+00
#> 3    S01 <NA> physella_acuta         MU log(response)  0.50312043  1.967142e+00
#> 4    S01 <NA>         cloeon         MU log(response)          NA -5.684342e-14
#> 5    S01 <NA>    hydrobiidae         MU log(response)  0.32158362  5.729279e-02
#> 6    S01 <NA>  lumbriculidae         MU log(response) -0.03509132  8.466980e-04
#>   p_adjusted
#> 1      0.235
#> 2      0.735
#> 3      0.625
#> 4      0.995
#> 5      0.995
#> 6      0.995
# }
# \donttest{
# Densities without their counts: Tweedie models.
zoo <- polazzo_zooplankton[polazzo_zooplankton$day == 14 &
  polazzo_zooplankton$herbicide == "absent", ]
design <- describe_design(zoo, c("insecticide", "nutrients"),
  control = c(insecticide = "absent", nutrients = "ambient"), unit = "mesocosm")
taxa <- c("cyclopoida", "nauplii", "simocephalus", "lecanidae", "ceriodafnia",
  "polyarthra", "daphnia")
zoo_test <- test_community(zoo, taxa, design, family = "tweedie",
  null_models = c("MU", "AD_taxa"), n_boot = 199, seed = 1)
#> Testing set S01: insecticide x nutrients
zoo_test
#> <must_community_test> 7 taxa; null models tested on every taxon: multiplicative (MU), additive truncated at zero (AD_taxa)
#> Models: tweedie GLM for each taxon (log link for MU, identity link for AD_taxa); pit.trap resampling of whole units (199); p-values adjusted with BH; seed 1
#> Statistic: MU, sum of drops in deviance scaled by the deviance of the null model; AD_taxa, sum of drops in deviance scaled by the deviance of the null model
#> Tests of the community (2 rows):
#>                                 combination   model n_taxa statistic df p_adj
#>  insecticide=chlorpyrifos + nutrients=added      MU      7      11.3  1  0.16
#>  insecticide=chlorpyrifos + nutrients=added AD_taxa      7      13.1  1  0.12
#>  taxa_deviating status
#>               0     ok
#>               0     ok
#> taxa_deviating: taxa whose adjusted p-value (within the test) is below 0.05; see `$taxa`.
zoo_test$diagnostics$power
#>          taxon    power note
#> 1   cyclopoida 1.851077     
#> 2      nauplii 1.711179     
#> 3 simocephalus 1.053419     
#> 4    lecanidae 1.130313     
#> 5  ceriodafnia 1.656151     
#> 6   polyarthra 1.540209     
#> 7      daphnia 1.490777     
# }
```
