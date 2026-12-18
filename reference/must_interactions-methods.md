# Summarise estimated interactions

[`summary()`](https://rdrr.io/r/base/summary.html) counts, for each
response, sampling time, null model and estimand, the interactions that
were tested and those that deviate from the null model, tabulates their
classes (see
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md))
and, with two or more null models, how often they agree (see
[`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md)).
To plot the interactions, see
[`plot.must_interactions()`](https://pabloamadorc.github.io/must/reference/plot.must_interactions.md).

## Usage

``` r
# S3 method for class 'must_interactions'
summary(object, alpha = 0.05, ...)
```

## Arguments

- object:

  A `must_interactions` object from
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

- alpha:

  Significance level applied to the adjusted p-values. Default 0.05.

- ...:

  Not used.

## Value

An object of class `summary.must_interactions`, a list with
`interactions` (one row per response, time, null model and estimand:
`n_sets`, `n_tested` (status `"ok"` or `"boundary"`), `n_deviating`
(adjusted p-value below `alpha`), `n_positive`, `n_negative`,
`n_boundary`, `n_not_estimable` and `n_other` (not identifiable, not
defined or not applicable)), `classes` (number of sets of each class per
response, time and null model), `agreement` (with two or more null
models: number of interactions per response, time and estimand that are
`n_robust`, `n_model_dependent`, `n_conflicting`, `n_none` or
`n_not_compared`, and, with an equivalence `margin`,
`n_robust_equivalent`, those within the margin under every null model;
`NULL` otherwise), `verdicts` (with an equivalence `margin` in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):
number of interactions per response, time, null model and estimand with
each verdict, `n_deviation`, `n_negligible`, `n_equivalent` and
`n_inconclusive`; `NULL` otherwise), `deviations` (one row per tested
net interaction, from
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md):
its class, `class_support`, the relative deviation with its interval,
`verdict` and `conclusion`) and `settings`.
[`print()`](https://rdrr.io/r/base/print.html) lists the largest
detected deviations with their class, magnitude and conclusion: a class
alone does not say how large a deviation is, nor whether it matters.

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
jars$algae <- stats::qpois(c(0.2, 0.35, 0.5, 0.65, 0.8)[jars$replicate], mu)
design <- describe_design(jars, c("salinity", "warming"),
  control = c(salinity = "ambient", warming = "no"), unit = "jar")
fits <- fit_responses(jars, "algae", design, residual_checks = FALSE,
  seed = 1, quiet = TRUE)
est <- estimate_interactions(fits, null_models = c("AD", "MU"), n_sim = 2000, seed = 1)
summary(est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (2): (observed - expected) /
#> reference [95% interval], resolution (half-width of the interval), conclusion
#> and class (Piggott et al. 2015) with the share of the draws that give it
#> (support):
#>  response                 combination model               relative resolution
#>     algae salinity=high + warming=yes    AD      0.25 [0.04, 0.42]       0.19
#>     algae salinity=high + warming=yes    MU -0.0013 [-0.11, 0.097]       0.11
#>                          conclusion class support
#>  deviation (relevance not assessed)    -A    0.99
#>                        inconclusive    AD        
#> 
#> Resolution: the intervals spanned +/-0.11 to 0.19 of the reference cell
#> (median 0.15); deviations smaller than this are detected in fewer than half
#> of the experiments like this one, and those detected are likely to be
#> overestimated (see design_analysis()).
#> 
#> No equivalence margin: the relevance of the deviations was not assessed, and
#> 1 interaction(s) without a detected deviation are inconclusive (set `margin`
#> in estimate_interactions()); these data could show equivalence only within
#> margins of +/-0.095 or wider (median of `min_margin`).
#> 
#> Deviating / tested interactions by sampling time:
#>  response model estimand all
#>     algae    AD      net 1/1
#>     algae    MU      net 0/1
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>  response model  all
#>     algae    AD 1 -A
#>     algae    MU 1 AD
#> 
#> Agreement between null models (AD, MU), robust/model-dependent/conflicting/none:
#>  response estimand     all
#>     algae      net 0/1/0/0
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
```
