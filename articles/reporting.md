# Reporting interactions by their magnitude

``` r

library(must)
```

Whether an interaction is “significant” depends on how many replicates
the experiment had as much as on the interaction. With the three to five
replicates of most multiple-stressor experiments, only large deviations
from a null model are detected, and the deviations that are detected are
those that happened to come out larger than the true one: they
exaggerate it, sometimes with the wrong sign (Gelman & Carlin 2014;
Burgess et al. 2022). Counts of synergisms and antagonisms inherit both
problems. This vignette follows the workflow of must from the planning
of an experiment to the report of its interactions by their magnitude:

1.  plan before the experiment: declare the smallest deviation that
    matters (the equivalence margin) and choose the replication by the
    resolution, power and exaggeration of the design;
2.  choose the null models from a hypothesis or with
    [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md);
3.  describe the design and fit the models;
4.  estimate the interactions with the margin;
5.  report every interaction by its magnitude, with its interval, the
    resolution of the experiment and its verdict;
6.  classify the interactions as a summary, next to their magnitudes;
7.  export every estimate, with its standard error, for future
    syntheses.

## How large must an interaction be to be detected?

The **resolution** of an experiment is the half-width of the interval of
an interaction, on the scale of the relative deviation, (observed −
expected) / reference. An estimate is significant when its interval
excludes zero, so a true deviation as large as the resolution is
detected in about half of the experiments, and smaller ones in fewer:
the resolution is the critical effect size of the design. When the true
deviation is small compared with the resolution, the detected deviations
are those that overestimated it.

The simulation installed with the package
([`vignette("small-sample")`](https://pabloamadorc.github.io/must/articles/small-sample.md))
gives both quantities for 2 × 2 experiments with 3 to 10 units per
treatment combination, analysed with the small-sample correction of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):

``` r

sim <- read.csv(system.file("simulations", "small_sample_correction.csv", package = "must"))
sim <- sim[sim$method == "small_sample" & sim$response != "sparse_counts", ]
resolution <- aggregate(resolution ~ units, data = sim[sim$deviation == 0, ],
                        FUN = function(x) round(100 * median(x)))
exaggeration <- aggregate(exaggeration ~ units + deviation, data = sim[sim$deviation > 0, ],
                          FUN = function(x) round(mean(x), 1))
names(resolution)[2] <- "resolution (% of control)"
resolution
#>   units resolution (% of control)
#> 1     3                        65
#> 2     4                        50
#> 3     6                        35
#> 4    10                        26
reshape(exaggeration, idvar = "units", timevar = "deviation", direction = "wide")
#>   units exaggeration.0.15 exaggeration.0.3
#> 1     3               3.8              2.2
#> 2     4               3.4              1.9
#> 3     6               2.9              1.6
#> 4    10               2.3              1.4
```

With three units per combination, an interaction had to be about half to
the whole of the control mean (median 65%) to be detected in half of the
experiments, and an interaction of 15% of the control that was detected
was, on average, more than three times too large. These are properties
of the design, known before the experiment, and they are what planning
should decide.

## 1. Planning: the margin and the number of units

The **equivalence margin** is the smallest deviation from the null model
that would matter, as a share of the response of the reference
combination. It comes from the question, not from the data: a change in
abundance that matters for the ecosystem, a regulatory threshold, the
variation among controls in earlier experiments. Declared before the
experiment, it decides what the analysis can conclude: a deviation, a
deviation too small to matter (negligible), an interaction shown to lie
within the margin (equivalent), or an inconclusive result.

[`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md)
repeats
[`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
on the same design with different numbers of units per treatment
combination. Here a 2 × 2 design for counts (negative binomial, control
mean 50), the two stressors alone at 60% and 70% of the control, and a
combination at its multiplicative expectation or 30% of the control
above it. Ten experiments per scenario keep this vignette fast; use a
few hundred to decide.

``` r

template <- expand.grid(a = c("0", "1"), b = c("0", "1"), unit = 1:3,
                        stringsAsFactors = FALSE)
template$id <- paste(template$a, template$b, template$unit)
template_design <- describe_design(template, c("a", "b"), control = c(a = "0", b = "0"),
                                   unit = "id")
plan <- plan_units(
  template, template_design, units = c(3, 6),
  control_mean = 50, effects = list(a = c("1" = 0.6), b = c("1" = 0.7)),
  family = "negative.binomial", parameters = list(size = 5),
  deviation = c(0, 0.3), truth = "MU", null_models = "MU", margin = 0.25,
  families = list(nbinom2 = glmmTMB::nbinom2()), residual_checks = FALSE,
  n_experiments = 10, estimate_args = list(n_sim = 500), target = 0.5,
  seed = 1, quiet = TRUE
)
plan
#> <must_plan> 3, 6 units per treatment combination; 10 experiments per size and deviation
#> Null models: MU; detected when the adjusted p < 0.05; margin 0.25
#> 
#>  units deviation null_model set         rate detected resolution exaggeration
#>      3         0         MU S01 type I error    0.100       0.62            -
#>      3       0.3         MU S01        power    0.200       0.63          3.4
#>      6         0         MU S01 type I error    0.000       0.40            -
#>      6       0.3         MU S01        power    0.200       0.48          2.0
#>  wrong_sign equivalent
#>           -      0.100
#>       0.000      0.000
#>           -      0.100
#>       0.000      0.000
#> resolution: median half-width of the intervals of the relative deviation; exaggeration and wrong_sign: of the detected interactions.
#> 
#> Fewest units for a resolution of at most 0.5:
#>  set null_model units_needed
#>  S01         MU            6
```

``` r

plot(plan)
```

![](reporting_files/figure-html/plan-plot-1.png)

`resolution` falls roughly with the square root of the number of units:
about 0.63 of the control with three units and 0.44 with six, so that
six units reach a target resolution of 0.5 (`units_needed`). A margin of
±25% can only be met (an interaction shown to be equivalent) when the
resolution is smaller than the margin, and a deviation of 30% is
detected reliably only when the resolution is well below it: here that
would take several times more units. A margin narrower than the
resolution of any affordable design is itself a result: the experiment
cannot answer the question asked of it, and another design (more units,
fewer treatment combinations, a stronger contrast) should be considered.

## 2–4. Null models, design, models and estimates

The zooplankton of a mesocosm experiment with an insecticide, a
herbicide and nutrients, three mesocosms per combination and four
samplings after the application (Polazzo & Rico 2021, CC0). The null
models are AD and MU, and the margin, ±25% of the reference combination,
is declared for illustration.

``` r

zoo <- polazzo_zooplankton[polazzo_zooplankton$day > 0, ]
design <- describe_design(
  zoo,
  stressors = c("insecticide", "herbicide", "nutrients"),
  control = c(insecticide = "absent", herbicide = "absent", nutrients = "ambient"),
  unit = "mesocosm",
  time = "day"
)
fits <- fit_responses(zoo, "total_density", design, residual_checks = FALSE,
                      seed = 1, quiet = TRUE)
est <- estimate_interactions(fits, null_models = c("AD", "MU"), margin = 0.25,
                             n_sim = 2000, seed = 2021)
```

Each interaction now carries, besides its estimate on the scale of its
null model, its relative deviation with its interval and standard error
(`relative`, `relative_lower`, `relative_upper`, `relative_se`), the
resolution (`resolution`) and the narrowest margin within which it could
have been shown equivalent (`min_margin`):

``` r

e <- est$estimates
overall <- e[e$component == "interaction" & e$estimand == "net" & e$time == "overall",
             c("stressors", "null_model", "relative", "relative_lower", "relative_upper",
               "resolution", "min_margin", "p_adjusted")]
overall[-(1:2)] <- lapply(overall[-(1:2)], signif, 2)
overall
#>                               stressors null_model relative relative_lower
#> 45                herbicide x nutrients         AD     0.82           -1.8
#> 50                herbicide x nutrients         MU     0.69           -6.5
#> 95              insecticide x nutrients         AD    -1.30           -6.0
#> 100             insecticide x nutrients         MU    -2.30          -22.0
#> 145             insecticide x herbicide         AD    -1.20           -5.5
#> 150             insecticide x herbicide         MU    -1.50          -14.0
#> 212 insecticide x herbicide x nutrients         AD    -1.30           -7.1
#> 219 insecticide x herbicide x nutrients         MU    -3.20          -79.0
#>     relative_upper resolution min_margin p_adjusted
#> 45            3.80        2.8        2.8       0.38
#> 50            3.10        4.8        4.1       0.52
#> 95            0.43        3.2        4.8       0.38
#> 100           0.25       11.0       16.0       0.51
#> 145           0.31        2.9        4.4       0.38
#> 150           0.17        6.9        9.8       0.51
#> 212           0.71        3.9        5.8       0.38
#> 219           0.40       40.0       45.0       0.52
```

With three mesocosms per combination, and nutrients that multiplied the
density of the zooplankton, the intervals of these interactions span
several times the density of the controls: the resolution of the
experiment, from 1.8 to 140 times the reference (median 3.7), is far
coarser than the margin of ±0.25.

## 5. Every interaction by its magnitude

[`summary()`](https://rdrr.io/r/base/summary.html) lists every net
interaction tested, in the order of the design, by its relative
deviation and interval, its resolution, its conclusion and its class,
before the counts:

``` r

summary(est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (40, first 12 shown): (observed
#> - expected) / reference [95% interval], resolution (half-width of the
#> interval), conclusion and class (Piggott et al. 2015) with the share of the
#> draws that give it (support):
#>       response    time                                combination model
#>  total_density       7         herbicide=diuron + nutrients=added    AD
#>  total_density       7         herbicide=diuron + nutrients=added    MU
#>  total_density      14         herbicide=diuron + nutrients=added    AD
#>  total_density      14         herbicide=diuron + nutrients=added    MU
#>  total_density      30         herbicide=diuron + nutrients=added    AD
#>  total_density      30         herbicide=diuron + nutrients=added    MU
#>  total_density      50         herbicide=diuron + nutrients=added    AD
#>  total_density      50         herbicide=diuron + nutrients=added    MU
#>  total_density overall         herbicide=diuron + nutrients=added    AD
#>  total_density overall         herbicide=diuron + nutrients=added    MU
#>  total_density       7 insecticide=chlorpyrifos + nutrients=added    AD
#>  total_density       7 insecticide=chlorpyrifos + nutrients=added    MU
#>            relative resolution   conclusion class support
#>    0.67 [-4.8, 6.2]        5.5 inconclusive    AD        
#>    0.063 [-20, 5.1]         13 inconclusive    AD        
#>       2 [-1.4, 7.6]        4.5 inconclusive    AD        
#>       2 [-5.8, 6.7]        6.3 inconclusive    AD        
#>    0.57 [-1.8, 2.3]        2.1 inconclusive    AD        
#>    0.64 [-1.7, 2.3]          2 inconclusive    AD        
#>    0.0059 [-2.5, 1]        1.8 inconclusive    AD        
#>  0.083 [-2.6, 0.88]        1.8 inconclusive    AD        
#>    0.82 [-1.8, 3.8]        2.8 inconclusive    AD        
#>    0.69 [-6.5, 3.1]        4.8 inconclusive    AD        
#>      -5 [-17, -1.1]        8.2 inconclusive    AD        
#>   -9.6 [-76, -0.88]         38    deviation    -S    1.00
#> 
#> Resolution: the intervals spanned +/-1.8 to 140 of the reference cell (median
#> 3.7); deviations smaller than this are detected in fewer than half of the
#> experiments like this one, and those detected are likely to be overestimated
#> (see design_analysis()).
#> 
#> Deviating / tested interactions by sampling time:
#>       response model estimand   7  14  30  50 overall
#>  total_density    AD      net 0/4 0/4 0/4 0/4     0/4
#>  total_density    MU      net 1/4 0/4 0/4 0/4     0/4
#>  total_density    AD     pure 0/1 0/1 0/1 0/1     0/1
#>  total_density    MU     pure 0/1 0/1 0/1 0/1     0/1
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>       response model          7   14   30   50 overall
#>  total_density    AD       4 AD 4 AD 4 AD 4 AD    4 AD
#>  total_density    MU 3 AD, 1 -S 4 AD 4 AD 4 AD    4 AD
#> 
#> Verdicts with an equivalence margin of +/-0.25 of the reference cell, deviation/negligible/equivalent/inconclusive:
#>       response model estimand       7      14      30      50 overall
#>  total_density    AD      net 0/0/0/4 0/0/0/4 0/0/0/4 0/0/0/4 0/0/0/4
#>  total_density    MU      net 1/0/0/3 0/0/0/4 0/0/0/4 0/0/0/4 0/0/0/4
#>  total_density    AD     pure 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1
#>  total_density    MU     pure 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1
#> 
#> Agreement between null models (AD, MU), robust/model-dependent/conflicting/none:
#>       response estimand       7      14      30      50 overall
#>  total_density      net 0/1/0/3 0/0/0/4 0/0/0/4 0/0/0/4 0/0/0/4
#>  total_density     pure 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1
#> 
#> Within the equivalence margin under every null model:
#>       response estimand 7 14 30 50 overall
#>  total_density      net 0  0  0  0       0
#>  total_density     pure 0  0  0  0       0
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
```

No interaction can be called equivalent, or a deviation too small to
matter: at the margin of ±25%, 39 of the 40 net interactions are
inconclusive. The only deviation detected (under MU, on day 7, -9.6
times the reference with an interval from -76 to -0.88) is the kind of
detection that, with this resolution, overstates the deviation.

The plots of the relative deviations put every null model on one axis,
with the margin as a band: an interval inside the band is a deviation
too small to matter, one that crosses an edge of the band leaves the
question open. Filled points are detected deviations, squares those
shown to lie within the margin.

``` r

plot(est, type = "models", time = "overall", per_page = 4)
```

![](reporting_files/figure-html/plot-1.png)

[`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md)
asks how informative the experiment was about a deviation of a plausible
size, by default the margin: the probability of detecting it (power),
how much the deviations detected overestimate it (exaggeration) and how
often they have the wrong sign. The plausible size must come from
outside these data; with the estimates themselves, the analysis only
restates the p-values (Gelman & Carlin 2014).

``` r

da <- design_analysis(est)
da <- da[da$time == "overall",
         c("stressors", "null_model", "relative", "resolution", "detected", "power",
           "exaggeration", "wrong_sign")]
da[c("relative", "resolution", "power", "exaggeration", "wrong_sign")] <-
  lapply(da[c("relative", "resolution", "power", "exaggeration", "wrong_sign")], signif, 2)
da
#>                              stressors null_model relative resolution detected
#> 9                herbicide x nutrients         AD     0.82        2.8    FALSE
#> 10               herbicide x nutrients         MU     0.69        4.8    FALSE
#> 19             insecticide x nutrients         AD    -1.30        3.2    FALSE
#> 20             insecticide x nutrients         MU    -2.30       11.0    FALSE
#> 29             insecticide x herbicide         AD    -1.20        2.9    FALSE
#> 30             insecticide x herbicide         MU    -1.50        6.9    FALSE
#> 47 insecticide x herbicide x nutrients         AD    -1.30        3.9    FALSE
#> 48 insecticide x herbicide x nutrients         AD     0.36        3.8    FALSE
#> 49 insecticide x herbicide x nutrients         MU    -3.20       40.0    FALSE
#> 50 insecticide x herbicide x nutrients         MU     0.36        2.7    FALSE
#>    power exaggeration wrong_sign
#> 9  0.054           12       0.31
#> 10 0.051           21       0.38
#> 19 0.052           16       0.35
#> 20 0.050           58       0.46
#> 29 0.053           14       0.33
#> 30 0.050           35       0.43
#> 47 0.052           19       0.37
#> 48 0.052           18       0.36
#> 49 0.050          190       0.49
#> 50 0.054           12       0.30
```

For a true deviation as large as the margin, the power of each test was
0.05 to 0.054, no more than the 5% of a test of no effect, and a
deviation of that size detected by this experiment would have been, on
average, 12 to 190 times too large, with the wrong sign in 30 to 49% of
the detections. Larger deviations can be given in `plausible` (for
example `design_analysis(est, plausible = 2)`, twice the reference).
This experiment can detect deviations of several times the density of
the controls, not of a quarter of it; reporting the magnitudes makes
this visible, where a list of significant results would not.

## 6. Classes as a summary

The classes of Piggott et al. (2015) summarise the signs of the effects
and of the deviation. They depend on what was detected, so they are
reported next to the magnitude and its interval, never instead of them:

``` r

cls <- classify_interactions(est)
cls[cls$time == "overall",
    c("stressors", "null_model", "class", "class_support", "relative", "verdict")]
#>                              stressors null_model class class_support
#> 9                herbicide x nutrients         AD    AD            NA
#> 10               herbicide x nutrients         MU    AD            NA
#> 19             insecticide x nutrients         AD    AD            NA
#> 20             insecticide x nutrients         MU    AD            NA
#> 29             insecticide x herbicide         AD    AD            NA
#> 30             insecticide x herbicide         MU    AD            NA
#> 39 insecticide x herbicide x nutrients         AD    AD            NA
#> 40 insecticide x herbicide x nutrients         MU    AD            NA
#>      relative      verdict
#> 9   0.8205013 inconclusive
#> 10  0.6939338 inconclusive
#> 19 -1.2848938 inconclusive
#> 20 -2.3468511 inconclusive
#> 29 -1.2080515 inconclusive
#> 30 -1.4809393 inconclusive
#> 39 -1.3157898 inconclusive
#> 40 -3.2285667 inconclusive
```

Every average over time is classed “AD”, no deviation detected, which
read alone would suggest that the stressors combine additively; the
magnitudes and the verdicts say that the experiment cannot tell.

## 7. Report and export

[`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
writes the methods, the results, by magnitude, and a checklist of what
the report of the experiment should give (Burgess et al. 2022):

``` r

report <- report_interactions(est, classes = cls)
cat(strwrap(report$results, width = 90), sep = "\n")
#> Under AD, the relative deviation of the net interaction of herbicide=diuron +
#> nutrients=added in total_density was +82% of the reference response (95% interval -180%
#> to +380%; resolution +/-280%): inconclusive, with neither a deviation nor equivalence
#> within +/-25% shown. Under AD, the relative deviation of the net interaction of
#> insecticide=chlorpyrifos + nutrients=added in total_density was -130% of the reference
#> response (95% interval -600% to +43%; resolution +/-320%): inconclusive, with neither a
#> deviation nor equivalence within +/-25% shown. Under AD, the relative deviation of the
#> net interaction of insecticide=chlorpyrifos + herbicide=diuron in total_density was -120%
#> of the reference response (95% interval -550% to +31%; resolution +/-290%): inconclusive,
#> with neither a deviation nor equivalence within +/-25% shown. Under AD, the relative
#> deviation of the net interaction of insecticide=chlorpyrifos + herbicide=diuron +
#> nutrients=added in total_density was -130% of the reference response (95% interval -710%
#> to +71%; resolution +/-390%): inconclusive, with neither a deviation nor equivalence
#> within +/-25% shown. Under MU, the relative deviation of the net interaction of
#> herbicide=diuron + nutrients=added in total_density was +69% of the reference response
#> (95% interval -650% to +310%; resolution +/-480%): inconclusive, with neither a deviation
#> nor equivalence within +/-25% shown. Under MU, the relative deviation of the net
#> interaction of insecticide=chlorpyrifos + nutrients=added in total_density was -230% of
#> the reference response (95% interval -2200% to +25%; resolution +/-1100%): inconclusive,
#> with neither a deviation nor equivalence within +/-25% shown. Under MU, the relative
#> deviation of the net interaction of insecticide=chlorpyrifos + herbicide=diuron in
#> total_density was -150% of the reference response (95% interval -1400% to +17%;
#> resolution +/-690%): inconclusive, with neither a deviation nor equivalence within +/-25%
#> shown. Under MU, the relative deviation of the net interaction of
#> insecticide=chlorpyrifos + herbicide=diuron + nutrients=added in total_density was -320%
#> of the reference response (95% interval -7900% to +40%; resolution +/-4000%):
#> inconclusive, with neither a deviation nor equivalence within +/-25% shown.
#> The deviations are averages over the sampling times. Every interaction, detected or not,
#> is given with its standard error in the table of estimates, for each sampling time and
#> for their average (supplementary material).
report$checklist[c("item", "status")]
#>                                                                                   item
#> 1                                 Smallest deviation that matters (equivalence margin)
#> 2                                                                          Replication
#> 3                                  Resolution of the experiment (critical effect size)
#> 4                         Magnitude and interval of every interaction, detected or not
#> 5                                Power and exaggeration for the deviation that matters
#> 6                                           Null models and the hypothesis behind them
#> 7 Means, standard deviations and units of every treatment combination, or the raw data
#>     status
#> 1 reported
#> 2 reported
#> 3 reported
#> 4 reported
#> 5 reported
#> 6   to add
#> 7   to add
```

[`effect_sizes()`](https://pabloamadorc.github.io/must/reference/effect_sizes.md)
gives every interaction, detected or not, with the information that a
synthesis needs: the relative deviation and its sampling variance (`yi`,
`vi`), the fewest units in a cell of its set and, for the interactions
detected, an interval adjusted for their selection (Benjamini &
Yekutieli 2005). Saved as a supplementary table, it lets later studies
combine the magnitudes instead of counting classes.

``` r

es <- effect_sizes(est)
nrow(es)
#> [1] 50
head(es[c("stressors", "time", "null_model", "yi", "vi", "min_units", "detected")])
#>               stressors time null_model         yi         vi min_units
#> 1 herbicide x nutrients    7         AD 0.66801483  5.9125067         3
#> 2 herbicide x nutrients    7         MU 0.06322722 31.4752359         3
#> 3 herbicide x nutrients   14         AD 2.03792657  4.5584429         3
#> 4 herbicide x nutrients   14         MU 1.99446747  7.3556252         3
#> 5 herbicide x nutrients   30         AD 0.57014734  0.7647547         3
#> 6 herbicide x nutrients   30         MU 0.63511200  0.6871024         3
#>   detected
#> 1    FALSE
#> 2    FALSE
#> 3    FALSE
#> 4    FALSE
#> 5    FALSE
#> 6    FALSE
utils::write.csv(es, file.path(tempdir(), "interactions.csv"), row.names = FALSE)
```

A meta-analysis of several such tables can start from
`metafor::rma.mv(yi, vi, random = ~ 1 | study, data = ...)`, remembering
that the interactions of one experiment share cells (the control above
all) and are therefore correlated.

## References

Benjamini, Y., & Yekutieli, D. (2005). False discovery rate-adjusted
multiple confidence intervals for selected parameters. *Journal of the
American Statistical Association*, 100(469), 71–81.
<https://doi.org/10.1198/016214504000001907>

Burgess, B. J., Jackson, M. C., & Murrell, D. J. (2022). Are experiment
sample sizes adequate to detect biologically important interactions
between multiple stressors? *Ecology and Evolution*, 12(9), e9289.
<https://doi.org/10.1002/ece3.9289>

Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
type S (sign) and type M (magnitude) errors. *Perspectives on
Psychological Science*, 9(6), 641–651.
<https://doi.org/10.1177/1745691614551642>

Piggott, J. J., Townsend, C. R., & Matthaei, C. D. (2015).
Reconceptualizing synergism and antagonism among multiple stressors.
*Ecology and Evolution*, 5(7), 1538–1547.
<https://doi.org/10.1002/ece3.1465>

Polazzo, F., & Rico, A. (2021). Effects of multiple stressors on the
dimensionality of ecological stability. *Ecology Letters*, 24(8),
1594–1606. <https://doi.org/10.1111/ele.13770>. Data:
<https://doi.org/10.5061/dryad.qfttdz0gt> (CC0 1.0).
