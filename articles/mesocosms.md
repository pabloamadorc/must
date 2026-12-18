# Two mesocosm experiments

This article applies the whole workflow of must, from the design to the
methods paragraph, to two outdoor mesocosm experiments whose data come
with the package: Polazzo & Rico (2021), with an insecticide, a
herbicide and nutrient enrichment, and Hermann et al. (2024), with an
insecticide and three temperature regimes.
[`vignette("must")`](https://pabloamadorc.github.io/must/articles/must.md)
explains each step; here the emphasis is on the choices that each data
set asks for and on how to read the results. The analyses illustrate the
package and do not replace those of the original articles.

Each analysis follows the same steps:

1.  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md):
    what the design identifies, with the samplings taken before the
    stressors were applied declared in `baseline`.
2.  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md):
    one model per response, with its error distribution chosen for the
    data.
3.  [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md):
    the null models that the guidelines of Schäfer & Piggott (2018) give
    for what is known about the stressors and for the effects of each
    stressor alone, estimated from the model.
4.  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md),
    [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
    and
    [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md):
    the interactions, their classes and whether the null models agree on
    them.
5.  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md):
    the methods and the table of decisions.

What
[`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md)
needs to know about the stressors is the same in both experiments. The
stressors do not act similarly, and one of them acts specifically on
physiology: chlorpyrifos (an inhibitor of acetylcholinesterase) and
diuron (an inhibitor of photosystem II) in the first experiment,
imidacloprid (which binds to the nicotinic acetylcholine receptors of
insects) in the second. The responses are densities, counts and a loss
of mass, not mortality, and with a single concentration of each
pesticide the stressor-effect relationships are not known. How the
sensitivities to the stressors are distributed and correlated is not
known either: those criteria are left unknown, so that every value is
tried.

``` r

library(must)
suggest <- function(fit) {
  suggest_null_models(fit, similar_action = FALSE, specific_action = TRUE,
                      mortality = FALSE, stressor_effect = FALSE)
}
```

The residual checks of
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
are switched off (`residual_checks = FALSE`) only so that this article
runs without the DHARMa package; in an analysis, keep the default.

## Insecticide, herbicide and nutrients

Polazzo & Rico (2021) used 24 outdoor mesocosms, three per combination
of a full factorial of chlorpyrifos (1 µg/L, or absent), diuron (18
µg/L, or absent) and nutrients (nitrogen and phosphorus added twice a
week, or ambient). The nutrient additions started four weeks before the
pesticides were applied, on day 0.

``` r

stressors <- c("insecticide", "herbicide", "nutrients")
control <- c(insecticide = "absent", herbicide = "absent", nutrients = "ambient")
```

### Phytoplankton

`polazzo_phytoplankton` has the density of each taxon and their total on
days -5, 7, 15 and 50. Day -5 precedes the pesticides but not the
nutrients, so it is a baseline for the pesticides only. Declared per
stressor in `baseline`, it stays in the model, and no interaction that
involves a pesticide is tested on it.

``` r

phyto_design <- describe_design(polazzo_phytoplankton, stressors, control,
                                unit = "mesocosm", time = "day",
                                baseline = list(insecticide = -5, herbicide = -5))
phyto_design$sets[, c("set_id", "stressors", "net_identifiable", "pure_identifiable")]
#>   set_id                           stressors net_identifiable pure_identifiable
#> 1    S01               herbicide x nutrients             TRUE                NA
#> 2    S02             insecticide x nutrients             TRUE                NA
#> 3    S03             insecticide x herbicide             TRUE                NA
#> 4    S04 insecticide x herbicide x nutrients             TRUE              TRUE
```

The full factorial identifies the three pairwise interactions and the
three-way one, whose pure interaction can be separated from the pairwise
ones. The densities are whole numbers, which
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
would take for counts; as densities, counts scaled to a volume (the
source does not give the unit), they are declared continuous in
`response_types`.

``` r

phyto_fit <- fit_responses(polazzo_phytoplankton, "total_density", phyto_design,
                           response_types = c(total_density = "continuous"),
                           residual_checks = FALSE, seed = 1, quiet = TRUE)
phyto_fit
#> <must_fit> 1 response(s); time structure: interaction; dispersion: common; random effects: (1 | .unit)
#> Residual checks: not run; seed: 1
#>   total_density: gamma_log (log link; continuous, declared), AIC 1740.6, n = 96, missing = 0, residual checks: not run; random effects: none
phyto_fit$fits$total_density$reason
#> [1] "The random intercept(s) for '.unit' had variance estimated at zero and were removed from the selected model (same maximum likelihood)."
```

A Gamma model with a log link fits best. The variance of its random
intercept per mesocosm was estimated at zero, and the intercept was
removed.

``` r

phyto_choice <- suggest(phyto_fit)
phyto_choice$null_models
#> [1] "AD" "MU" "DO"
table(phyto_choice$sets$type, phyto_choice$sets$time)
#>                   
#>                    15 50 7
#>   all neutral       0  1 1
#>   double neutral    1  3 3
#>   positive neutral  3  0 0
```

The guidelines leave the three null models of Madge Pimentel et
al. (2025): simple addition (AD), the multiplicative model (MU) and
dominance (DO). The stress addition model needs mortality as the effect,
concentration addition stressors that act similarly, and dominance stays
because the correlation of the sensitivities is unknown. In most sets
and days the single effects are too uncertain to have a direction (types
of Piggott et al. 2015); on day 15 the insecticide alone increased the
phytoplankton.

``` r

phyto_est <- estimate_interactions(phyto_fit, null_models = phyto_choice, n_sim = 4000,
                                   seed = 2021)
e <- phyto_est$estimates
# Effects of each stressor alone, as multiples of the control density
single <- e[e$order == 3L & e$component == "single" & e$null_model == "MU",
            c("time", "stressor", "estimate", "lower", "upper", "p_adjusted")]
single[c("estimate", "lower", "upper")] <- round(exp(single[c("estimate", "lower", "upper")]), 1)
single$p_adjusted <- signif(single$p_adjusted, 2)
single
#>        time    stressor estimate lower upper p_adjusted
#> 140       7 insecticide      7.0   1.1  48.7     0.0620
#> 141       7   herbicide      3.0   0.4  19.8     0.2400
#> 142       7   nutrients      7.0   0.9  50.4     0.1800
#> 155      15 insecticide      8.0   1.2  56.3     0.0620
#> 156      15   herbicide      3.0   0.5  21.0     0.2400
#> 157      15   nutrients      3.8   0.5  25.5     0.2400
#> 170      50 insecticide      3.8   0.5  27.7     0.1700
#> 171      50   herbicide      4.7   0.6  32.6     0.2400
#> 172      50   nutrients      0.8   0.1   5.3     0.7800
#> 185 overall insecticide      6.0   2.0  18.2     0.0025
#> 186 overall   herbicide      3.5   1.1  10.7     0.0280
#> 187 overall   nutrients      2.8   0.9   8.3     0.0800
summary(phyto_est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (44, first 12 shown): (observed
#> - expected) / reference [95% interval], resolution (half-width of the
#> interval), conclusion and class (Piggott et al. 2015) with the share of the
#> draws that give it (support):
#>       response    time                        combination model
#>  total_density       7 herbicide=diuron + nutrients=added    AD
#>  total_density       7 herbicide=diuron + nutrients=added    MU
#>  total_density       7 herbicide=diuron + nutrients=added    DO
#>  total_density      15 herbicide=diuron + nutrients=added    AD
#>  total_density      15 herbicide=diuron + nutrients=added    MU
#>  total_density      15 herbicide=diuron + nutrients=added    DO
#>  total_density      50 herbicide=diuron + nutrients=added    AD
#>  total_density      50 herbicide=diuron + nutrients=added    MU
#>  total_density      50 herbicide=diuron + nutrients=added    DO
#>  total_density overall herbicide=diuron + nutrients=added    AD
#>  total_density overall herbicide=diuron + nutrients=added    MU
#>  total_density overall herbicide=diuron + nutrients=added    DO
#>            relative resolution                         conclusion class support
#>     -8 [-57, -0.17]         29                       inconclusive    AD        
#>   -20 [-590, -0.13]        290                       inconclusive    AD        
#>      -2 [-15, 0.23]        7.8                       inconclusive              
#>   -5.6 [-40, -0.31]         20                       inconclusive    AD        
#>    -11 [-310, -0.3]        150                       inconclusive    AD        
#>   -2.8 [-12, -0.23]        5.8                       inconclusive              
#>    -4.1 [-33, 0.31]         17                       inconclusive    AD        
#>  -3.3 [-100, 0.069]         52                       inconclusive    AD        
#>  -0.45 [-4.2, 0.38]        2.3                       inconclusive              
#>      -5.9 [-34, -2]         16 deviation (relevance not assessed)    -S    0.99
#>    -11 [-300, -2.1]        150 deviation (relevance not assessed)    -S    1.00
#>  -1.7 [-7.4, -0.37]        3.5 deviation (relevance not assessed)              
#> 
#> Resolution: the intervals spanned +/-2.3 to 8900 of the reference cell
#> (median 35); deviations smaller than this are detected in fewer than half of
#> the experiments like this one, and those detected are likely to be
#> overestimated (see design_analysis()).
#> 
#> No equivalence margin: the relevance of the deviations was not assessed, and
#> 40 interaction(s) without a detected deviation are inconclusive (set `margin`
#> in estimate_interactions()); these data could show equivalence only within
#> margins of +/-42 or wider (median of `min_margin`).
#> 
#> Deviating / tested interactions by sampling time:
#>       response model estimand   7  15  50 overall
#>  total_density    AD      net 0/4 0/4 0/4     1/4
#>  total_density    MU      net 0/4 0/4 0/4     1/4
#>  total_density    DO      net 0/3 0/3 0/3     2/3
#>  total_density    AD     pure 1/1 0/1 1/1     1/1
#>  total_density    MU     pure 1/1 1/1 1/1     1/1
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>       response model    7   15   50    overall
#>  total_density    AD 4 AD 4 AD 4 AD 3 AD, 1 -S
#>  total_density    MU 4 AD 4 AD 4 AD 3 AD, 1 -S
#> 
#> Agreement between null models (AD, MU, DO), robust/model-dependent/conflicting/none:
#>       response estimand       7      15      50 overall
#>  total_density      net 0/0/0/4 0/0/0/4 0/0/0/4 1/1/0/2
#>  total_density     pure 1/0/0/0 0/1/0/0 1/0/0/0 1/0/0/0
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
```

On single days none of these effects is significant once the p-values
are adjusted across sets and days, but averaged over the samplings the
insecticide alone multiplied the phytoplankton by 6 and the herbicide
alone by 3.5. Few interactions deviate from the null models, mostly in
the averages over time:

``` r

phyto_agreement <- compare_null_models(phyto_est)
phyto_agreement[phyto_agreement$agreement %in% c("robust", "model_dependent", "conflicting"),
                c("time", "stressors", "estimand", "AD", "MU", "DO", "agreement")]
#>       time                           stressors estimand AD MU   DO
#> 4  overall               herbicide x nutrients      net  -  -    -
#> 12 overall             insecticide x herbicide      net  0  0    -
#> 14       7 insecticide x herbicide x nutrients     pure  +  + <NA>
#> 16      15 insecticide x herbicide x nutrients     pure  0  + <NA>
#> 18      50 insecticide x herbicide x nutrients     pure  +  + <NA>
#> 20 overall insecticide x herbicide x nutrients     pure  +  + <NA>
#>          agreement
#> 4           robust
#> 12 model_dependent
#> 14          robust
#> 16 model_dependent
#> 18          robust
#> 20          robust
phyto_classes <- classify_interactions(phyto_est)
phyto_classes[phyto_classes$time == "overall" & phyto_classes$null_model != "DO",
              c("stressors", "null_model", "single_codes", "code_interaction", "class")]
#>                              stressors null_model
#> 10               herbicide x nutrients         AD
#> 11               herbicide x nutrients         MU
#> 22             insecticide x nutrients         AD
#> 23             insecticide x nutrients         MU
#> 34             insecticide x herbicide         AD
#> 35             insecticide x herbicide         MU
#> 46 insecticide x herbicide x nutrients         AD
#> 47 insecticide x herbicide x nutrients         MU
#>                               single_codes code_interaction class
#> 10                herbicide +; nutrients 0               --    -S
#> 11                herbicide +; nutrients 0               --    -S
#> 22              insecticide +; nutrients 0                0    AD
#> 23              insecticide +; nutrients 0                0    AD
#> 34              insecticide +; herbicide +                0    AD
#> 35              insecticide +; herbicide +                0    AD
#> 46 insecticide +; herbicide +; nutrients 0                0    AD
#> 47 insecticide +; herbicide +; nutrients 0                0    AD
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
`type = "models"` draws them under each null model, as deviations
relative to the control; here the three pairs averaged over the
samplings (the three stressors together, whose bloom dwarfs them, are
left out):

``` r

pairs <- unique(e$set_id[e$order == 2L])
plot(phyto_est, type = "models", time = "overall", set_id = pairs)
```

![](mesocosms_files/figure-html/phyto-models-1.png)

The mean densities explain them:

``` r

after <- polazzo_phytoplankton[polazzo_phytoplankton$day > 0, ]
treatment <- paste(after$insecticide, after$herbicide, after$nutrients, sep = " / ")
phyto_means <- round(tapply(after$total_density, list(treatment, after$day), mean))
phyto_means
#>                                     7    15   50
#> absent / absent / added          3308  2127 1302
#> absent / absent / ambient         471   555 1679
#> absent / diuron / added           501   115  549
#> absent / diuron / ambient        1413  1642 7855
#> chlorpyrifos / absent / added    2283  4405 1329
#> chlorpyrifos / absent / ambient  3297  4438 6365
#> chlorpyrifos / diuron / added   63345 25668 1655
#> chlorpyrifos / diuron / ambient  3224  9617  608
```

- **Herbicide and nutrients.** Diuron alone increased the phytoplankton,
  nutrients alone did not change it on average, and together they kept
  it at or below the density of the controls. Averaged over the
  samplings, every null model flags this deviation (`robust`), and the
  classes call it a negative synergism (−S) under AD and MU.
- **The two pesticides.** Only dominance flags their interaction
  (`model_dependent`): whether it deviates depends on the mechanism
  assumed, and the guidelines leave that open because the correlation of
  the sensitivities is unknown.
- **The three stressors.** Their net deviation is not significant, but
  the pure three-way interaction is positive under AD and MU: with the
  three stressors together the phytoplankton bloomed (on day 7, 19 times
  the density with nutrients alone) beyond what the pairwise
  interactions explain.

### Macroinvertebrates

`polazzo_macroinvertebrates` counts the individuals of each taxon on
days -32, 15, 30 and 50. Day -32 precedes every stressor, so it is a
common baseline. Besides the total, the analysis follows *Cloeon*, a
mayfly, an insect group sensitive to organophosphate insecticides such
as chlorpyrifos.

``` r

macro_design <- describe_design(polazzo_macroinvertebrates, stressors, control,
                                unit = "mesocosm", time = "day", baseline = -32)
macro_fit <- fit_responses(polazzo_macroinvertebrates, c("total_abundance", "cloeon"),
                           macro_design, residual_checks = FALSE, seed = 1, quiet = TRUE)
macro_fit
#> <must_fit> 2 response(s); time structure: interaction; dispersion: common; random effects: (1 | .unit)
#> Residual checks: not run; seed: 1
#>   total_abundance: nbinom2 (log link; count, detected), AIC 1200.4, n = 95, missing = 1, residual checks: not run
#>   cloeon: nbinom2 (log link; count, detected), AIC 769.2, n = 96, missing = 0, residual checks: not run; random effects: none
```

Both are counts, and the negative binomial fits both; the total of one
sample is missing in the source and that sample is left out. The
guidelines leave the same three null models:

``` r

macro_choice <- suggest(macro_fit)
macro_choice$null_models
#> [1] "AD" "MU" "DO"
macro_est <- estimate_interactions(macro_fit, null_models = macro_choice, n_sim = 4000,
                                   seed = 2021)
summary(macro_est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (72, first 12 shown): (observed
#> - expected) / reference [95% interval], resolution (half-width of the
#> interval), conclusion and class (Piggott et al. 2015):
#>         response    time                        combination model
#>  total_abundance      15 herbicide=diuron + nutrients=added    AD
#>  total_abundance      15 herbicide=diuron + nutrients=added    MU
#>  total_abundance      15 herbicide=diuron + nutrients=added    DO
#>  total_abundance      30 herbicide=diuron + nutrients=added    AD
#>  total_abundance      30 herbicide=diuron + nutrients=added    MU
#>  total_abundance      30 herbicide=diuron + nutrients=added    DO
#>  total_abundance      50 herbicide=diuron + nutrients=added    AD
#>  total_abundance      50 herbicide=diuron + nutrients=added    MU
#>  total_abundance      50 herbicide=diuron + nutrients=added    DO
#>  total_abundance overall herbicide=diuron + nutrients=added    AD
#>  total_abundance overall herbicide=diuron + nutrients=added    MU
#>  total_abundance overall herbicide=diuron + nutrients=added    DO
#>            relative resolution   conclusion class
#>    0.35 [-0.9, 1.4]        1.1 inconclusive    AD
#>   0.45 [-0.98, 1.3]        1.2 inconclusive    AD
#>  0.34 [-0.29, 0.63]       0.46 inconclusive      
#>    0.25 [-1.2, 1.3]        1.2 inconclusive    AD
#>    0.37 [-1.4, 1.3]        1.4 inconclusive    AD
#>  0.28 [-0.43, 0.59]       0.51 inconclusive      
#>   0.69 [-0.84, 2.3]        1.6 inconclusive    AD
#>    0.79 [-1.3, 2.3]        1.8 inconclusive    AD
#>  0.17 [-0.63, 0.59]       0.61 inconclusive      
#>   0.43 [-0.54, 1.3]        0.9 inconclusive    AD
#>   0.54 [-0.76, 1.3]          1 inconclusive    AD
#>   0.26 [-0.22, 0.5]       0.36 inconclusive      
#> 
#> Resolution: the intervals spanned +/-0.27 to 16 of the reference cell (median
#> 1.2); deviations smaller than this are detected in fewer than half of the
#> experiments like this one, and those detected are likely to be overestimated
#> (see design_analysis()).
#> 
#> No equivalence margin: the relevance of the deviations was not assessed, and
#> 72 interaction(s) without a detected deviation are inconclusive (set `margin`
#> in estimate_interactions()); these data could show equivalence only within
#> margins of +/-1.3 or wider (median of `min_margin`).
#> 
#> Deviating / tested interactions by sampling time:
#>         response model estimand  15  30  50 overall
#>  total_abundance    AD      net 0/4 0/4 0/4     0/4
#>  total_abundance    MU      net 0/4 0/4 0/4     0/4
#>  total_abundance    DO      net 0/3 0/3 0/3     0/3
#>  total_abundance    AD     pure 0/1 0/1 0/1     0/1
#>  total_abundance    MU     pure 0/1 0/1 0/1     0/1
#>           cloeon    AD      net 0/1 0/4 0/4     0/1
#>           cloeon    MU      net 0/1 0/4 0/4     0/1
#>           cloeon    DO      net 0/1 0/3 0/3     0/1
#>           cloeon    AD     pure 0/0 0/1 0/1     0/0
#>           cloeon    MU     pure 0/0 0/1 0/1     0/0
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>         response model   15   30   50 overall
#>  total_abundance    AD 4 AD 4 AD 4 AD    4 AD
#>  total_abundance    MU 4 AD 4 AD 4 AD    4 AD
#>           cloeon    AD 1 AD 4 AD 4 AD    1 AD
#>           cloeon    MU 1 AD 4 AD 4 AD    1 AD
#> 
#> Agreement between null models (AD, MU, DO), robust/model-dependent/conflicting/none:
#>         response estimand      15      30      50 overall
#>  total_abundance      net 0/0/0/4 0/0/0/4 0/0/0/4 0/0/0/4
#>  total_abundance     pure 0/0/0/1 0/0/0/1 0/0/0/1 0/0/0/1
#>           cloeon      net 0/0/0/1 0/0/0/4 0/0/0/4 0/0/0/1
#>           cloeon     pure 0/0/0/0 0/0/0/1 0/0/0/1 0/0/0/0
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
```

The total, 39% of which are the snail *Physella acuta*, shows no effect
and no interaction. *Cloeon* tells another story:

``` r

day15 <- polazzo_macroinvertebrates[polazzo_macroinvertebrates$day == 15, ]
with(day15, tapply(cloeon, list(insecticide, paste(herbicide, nutrients, sep = " / ")),
                   paste, collapse = ", "))
#>              absent / added absent / ambient diuron / added diuron / ambient
#> absent       "54, 97, 50"   "4, 68, 35"      "21, 84, 101"  "27, 24, 37"    
#> chlorpyrifos "0, 0, 0"      "0, 0, 0"        "0, 0, 1"      "0, 0, 0"
e <- macro_est$estimates
e[e$response == "cloeon" & e$order == 3L & e$component == "single" & e$null_model == "AD",
  c("time", "stressor", "estimate", "p_adjusted", "status")]
#>        time    stressor   estimate   p_adjusted        status
#> 325      15 insecticide -35.666667 6.416802e-05      boundary
#> 326      15   herbicide  -6.333333 7.710000e-01            ok
#> 327      15   nutrients  31.333333 4.995000e-01            ok
#> 340      30 insecticide -51.666667 2.317500e-01            ok
#> 341      30   herbicide -47.000000 6.255000e-01            ok
#> 342      30   nutrients -54.000000 3.075000e-01            ok
#> 355      50 insecticide  -2.000000 8.875000e-01            ok
#> 356      50   herbicide  -7.000000 7.710000e-01            ok
#> 357      50   nutrients  12.000000 4.995000e-01            ok
#> 370 overall insecticide         NA           NA not_estimable
#> 371 overall   herbicide -20.111111 2.080000e-01            ok
#> 372 overall   nutrients  -3.555556 8.435000e-01            ok
with(e[e$response == "cloeon" & e$component == "interaction", ], table(status, time))
#>                time
#> status          15 30 50 overall
#>   not_defined    1  1  1       1
#>   not_estimable 10  0  0      10
#>   ok             3 13 13       3
```

Two weeks after the application, chlorpyrifos had eliminated *Cloeon*
from every mesocosm but one. The effect of the insecticide alone is then
tested from the probability of observing only zeros if *Cloeon* had kept
the density of the controls (`status = "boundary"`; adjusted p \<
0.001). The interactions that need the mesocosms with the insecticide
alone cannot be measured on that day (`not_estimable`): once a stressor
alone has eliminated the response, nothing is left on which the other
stressors could add or multiply. From day 30 the effect of the
insecticide is no longer detected, and no interaction is detected
either. A community total can hide the loss of its most sensitive taxa.

### Zooplankton community

The analyses above take one response at a time.
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
asks whether the stressors interact on the community as a whole, through
two of its properties: the total density of its taxa and their richness,
the expected number of taxa found in a sample. It needs a model for each
taxon. Here they are the taxa of `polazzo_zooplankton` found in at least
a quarter of the samples after the application, all fitted with a
Tweedie distribution: their densities have many zeros, and the richness
is computed from the probability of a zero that each model gives.

``` r

zoo_taxa <- names(attr(polazzo_zooplankton, "taxa"))
after <- polazzo_zooplankton$day > 0
present <- vapply(zoo_taxa, function(taxon) mean(polazzo_zooplankton[[taxon]][after] > 0),
                  numeric(1))
common <- zoo_taxa[present >= 0.25]
pz_design <- describe_design(polazzo_zooplankton, stressors, control, unit = "mesocosm",
                             time = "day", baseline = list(insecticide = -5, herbicide = -5))
pz_fit <- fit_responses(polazzo_zooplankton, common, pz_design,
                        families = list(tweedie = glmmTMB::tweedie()),
                        residual_checks = FALSE, seed = 1, quiet = TRUE)
fitted <- common[vapply(pz_fit$fits, function(f) f$status == "ok", logical(1))]
setdiff(common, fitted)
#> [1] "ostracoda"
```

The ostracods, absent from the controls at most samplings, could not be
fitted.
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
does not leave a taxon out by itself, so the community analysed is that
of the other 11 taxa, given in `taxa`:

``` r

community <- estimate_community(pz_fit, taxa = fitted, n_sim = 4000, seed = 2021)
e <- community$estimates
deviating <- e[e$component == "interaction" & e$status == "ok" & e$p_adjusted < 0.05, ]
deviating[, c("response", "time", "stressors", "null_model", "observed", "expected",
              "estimate", "p_adjusted")]
#>      response time                           stressors null_model   observed
#> 115  richness    7               herbicide x nutrients         AD   6.058928
#> 120  richness    7               herbicide x nutrients         MU   6.058928
#> 205 abundance    7             insecticide x nutrients    AD_taxa 185.190893
#> 330  richness   14             insecticide x nutrients    MU_taxa   5.942307
#> 606 abundance    7 insecticide x herbicide x nutrients    AD_taxa 215.889084
#>        expected   estimate p_adjusted
#> 115    9.357235 -0.4926559      0.008
#> 120    9.621178 -0.5320800      0.008
#> 205 1560.278074 -4.1589188      0.048
#> 330    4.142854  0.2163915      0.036
#> 606 1635.043510 -4.2921992      0.048
```

Effects and interactions are relative changes of each property from the
control (`scale = "response / control"`), and `observed` and `expected`
give the property itself in the combination. Under the compositional
null model of Thompson et al. (2018), `AD_taxa`, the stressors add their
effects on each taxon, and the community they predict is compared with
the one observed. On day 7, the insecticide and the nutrients together
left a total density of 185 (in the unit of the source) where the
compositional model expects 1560 (adjusted p = 0.048), a deviation that
the additive model of the total does not detect (adjusted p = 0.12). The
models of each taxon show where the density went (`observed` is the mean
density with both stressors and `expected` the one that adding their
effects predicts):

``` r

taxa_est <- estimate_interactions(pz_fit, null_models = "AD", inference = "delta")
t7 <- taxa_est$estimates
t7 <- t7[t7$time == "7" & t7$stressors == "insecticide x nutrients" &
           t7$component == "interaction", c("response", "observed", "expected")]
t7[order(-t7$expected), ]
#>          response  observed   expected
#> 1020   polyarthra 12.461725 942.010906
#> 690       nauplii 63.052324 491.238900
#> 800     lecanidae 55.778274  42.840267
#> 250    cyclopoida 24.192517  19.383688
#> 580   ceriodafnia  3.570569  10.350574
#> 140  simocephalus  0.800000   6.733333
#> 30        daphnia        NA         NA
#> 360      alonella        NA         NA
#> 470         alona        NA         NA
#> 910     lepadella        NA         NA
#> 1130 testudinella        NA         NA
```

The rotifer *Polyarthra*, which the insecticide alone multiplied while
the cladocerans disappeared, and the copepod nauplii, which the
nutrients alone multiplied, were far scarcer with both stressors than
with either alone.

The richness shows the other side of the argument of Thompson et al.
(2018). On day 7, the herbicide and the nutrients each raised the
richness alone, but together they left 6.1 taxa per sample, fewer than
the 9.4 and 9.6 that the additive and multiplicative models of the
richness expect (adjusted p = 0.008 for both). In how many of the three
mesocosms of each combination was each taxon found?

``` r

day7 <- polazzo_zooplankton[polazzo_zooplankton$day == 7 &
                              polazzo_zooplankton$insecticide == "absent", ]
cell <- paste(day7$herbicide, day7$nutrients, sep = " / ")
found <- sapply(day7[fitted], function(x) tapply(x > 0, cell, sum))
found
#>                  daphnia simocephalus cyclopoida alonella alona ceriodafnia
#> absent / added         3            3          3        2     2           3
#> absent / ambient       1            3          3        3     2           3
#> diuron / added         3            3          3        3     2           3
#> diuron / ambient       2            3          3        2     2           3
#>                  nauplii lecanidae lepadella polyarthra testudinella
#> absent / added         3         2         2          3            0
#> absent / ambient       3         3         0          3            1
#> diuron / added         3         0         0          0            0
#> diuron / ambient       3         3         2          3            3
lost <- colnames(found)[found["diuron / added", ] == 0 &
                          pmax(found["diuron / ambient", ], found["absent / added", ]) > 0]
```

4 taxa found with one of the stressors alone (Lecanidae, Lepadella,
Polyarthra, Testudinella) were absent from every mesocosm with both. The
null models of the richness add or multiply the changes in the number of
taxa, whichever the taxa: a taxon gained with each stressor alone counts
twice, and a taxon that each stressor reduces without eliminating it is
never expected to be lost. Whether the loss exceeds what the effects on
each taxon imply is what the compositional models would tell, but here
they cannot:

``` r

richness7 <- e[e$response == "richness" & e$time == "7" &
                 e$stressors == "herbicide x nutrients" & e$component == "interaction" &
                 e$null_model %in% c("AD_taxa", "MU_taxa"), ]
for (i in seq_len(nrow(richness7))) {
  writeLines(strwrap(paste0(richness7$null_model[[i]], " (", richness7$status[[i]], "): ",
                            richness7$reason[[i]]), width = 80))
}
#> AD_taxa (not_estimable): Whether 'polyarthra' would persist under the additive
#> compositional model is too uncertain (the sum of the effects of the stressors
#> on it is below zero in 20% to 80% of the draws): the expected richness is then
#> biased and its test unreliable. The total abundance is not affected.
#> MU_taxa (not_defined): The multiplicative compositional model is not defined:
#> 'lepadella' had only zeros in the reference cell but not with some stressor
#> alone.
```

Under the additive compositional model, a taxon whose expected density
with both stressors is close to zero, compared with its uncertainty, is
expected to persist in some simulation draws and to be lost in others;
the expected richness is then biased, and its tests reject true null
models too often, so
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
leaves it unestimated. With three mesocosms per combination that
happened in 20 of the 20 sets and times. The multiplicative
compositional model is not defined when a taxon absent from the controls
appears with a stressor alone. The compositional model also has a blind
spot of its own: a stressor that favours a taxon combined with one that
eliminates it alone, whose expected effect cannot exceed the density of
the taxon (Thompson et al. 2018); the means of each taxon, as above,
show whether a deviation comes from such taxa.

### The community as a whole

[`test_community()`](https://pabloamadorc.github.io/must/reference/test_community.md)
tests a null model on all the taxa at once, as the multivariate
generalised linear models that Szöcs et al. (2015) proposed for mesocosm
experiments. Under the multiplicative null model, the default, each
taxon gets a model with a log link, with and without the interaction of
the stressors (without it, the effects of the stressors multiply on each
taxon, as MU expects); the sum of the statistics of the taxa is the test
of the community, with p-values from resampling whole mesocosms under
the null model. Counts are modelled with the negative binomial models of
the package mvabund, which suits the macroinvertebrates: here the taxa
found in at least half of the samples after the application (and without
missing counts).

``` r

macro_taxa <- names(attr(polazzo_macroinvertebrates, "taxa"))
after <- polazzo_macroinvertebrates$day > 0
frequent <- vapply(macro_taxa, function(taxon) {
  mean(polazzo_macroinvertebrates[[taxon]][after] > 0)
}, numeric(1))
complete <- vapply(macro_taxa, function(taxon) !anyNA(polazzo_macroinvertebrates[[taxon]]),
                   logical(1))
macro_common <- macro_taxa[frequent >= 0.5 & complete]
community_test <- test_community(polazzo_macroinvertebrates, macro_common, macro_design,
                                 n_boot = 499, seed = 2021, quiet = TRUE)
community_test
#> <must_community_test> 11 taxa; null model tested on every taxon: multiplicative (MU)
#> Models: negative.binomial GLM for each taxon (log link for MU); pit.trap resampling of whole units (499); p-values adjusted with BH; seed 2021
#> Statistic: MU, sum of likelihood-ratio statistics
#> Tests of the community (16 rows, first 12 shown):
#>     time                                 combination n_taxa statistic df p_adj
#>       15          herbicide=diuron + nutrients=added     11      17.8  1  0.47
#>       30          herbicide=diuron + nutrients=added     11      11.3  1  0.50
#>       50          herbicide=diuron + nutrients=added     11      20.4  1  0.47
#>  overall          herbicide=diuron + nutrients=added     11      50.1  3  0.36
#>       15  insecticide=chlorpyrifos + nutrients=added     11      19.9  1  0.47
#>       30  insecticide=chlorpyrifos + nutrients=added     11      23.1  1  0.47
#>       50  insecticide=chlorpyrifos + nutrients=added     11      19.2  1  0.47
#>  overall  insecticide=chlorpyrifos + nutrients=added     11      71.6  3  0.36
#>       15 insecticide=chlorpyrifos + herbicide=diuron     11      30.1  1  0.43
#>       30 insecticide=chlorpyrifos + herbicide=diuron     11      12.7  1  0.53
#>       50 insecticide=chlorpyrifos + herbicide=diuron     11      32.0  1  0.43
#>  overall insecticide=chlorpyrifos + herbicide=diuron     11      67.1  3  0.36
#>  taxa_deviating status
#>               0     ok
#>               0     ok
#>               0     ok
#>               0     ok
#>               0     ok
#>               0     ok
#>               0     ok
#>               0     ok
#>               1     ok
#>               0     ok
#>               0     ok
#>               0     ok
#> taxa_deviating: taxa whose adjusted p-value (within the test) is below 0.05; see `$taxa`.
```

Each row is a test of the community: whether any of its taxa deviates
from MU, with one degree of freedom per sampling time. `$taxa` says
which taxa deviate, with their net interaction under MU on the log scale
(positive when the combination has more individuals than MU expects) and
a p-value adjusted across the taxa of the test:

``` r

taxa_test <- community_test$taxa
taxa_test[taxa_test$p_adjusted < 0.05, ]
#>    set_id time        taxon null_model         scale estimate statistic
#> 96    S03   15 notonectidae         MU log(response) -2.80336  13.45961
#>    p_adjusted
#> 96      0.038
```

Of the 16 tests of the community, none detected a deviation from MU once
the p-values were adjusted across sets and times (smallest adjusted p =
0.36).

The zooplankton of `polazzo_zooplankton` are densities, and the source
does not give the volumes that would turn them back into counts.
Densities that come with their counts are tested from the counts, with
the volume of each sample as `effort` (an offset in the models of the
counts); without them, `family = "tweedie"` models the densities
themselves with a Tweedie distribution, whose power is estimated for
each taxon, and resamples the mesocosms with the PIT-trap (Warton et
al. 2017). Here, the taxa analysed above:

``` r

zoo_test <- test_community(polazzo_zooplankton, fitted, pz_design, family = "tweedie",
                           n_boot = 199, seed = 2021, quiet = TRUE)
print(zoo_test, n = 20)
#> <must_community_test> 11 taxa; null model tested on every taxon: multiplicative (MU)
#> Models: tweedie GLM for each taxon (log link for MU); pit.trap resampling of whole units (199); p-values adjusted with BH; seed 2021
#> Statistic: MU, sum of drops in deviance scaled by the deviance of the null model
#> Tests of the community (20 rows):
#>     time                                                   combination n_taxa
#>        7                            herbicide=diuron + nutrients=added     11
#>       14                            herbicide=diuron + nutrients=added     11
#>       30                            herbicide=diuron + nutrients=added     11
#>       50                            herbicide=diuron + nutrients=added     11
#>  overall                            herbicide=diuron + nutrients=added     11
#>        7                    insecticide=chlorpyrifos + nutrients=added     11
#>       14                    insecticide=chlorpyrifos + nutrients=added     11
#>       30                    insecticide=chlorpyrifos + nutrients=added     11
#>       50                    insecticide=chlorpyrifos + nutrients=added     11
#>  overall                    insecticide=chlorpyrifos + nutrients=added     11
#>        7                   insecticide=chlorpyrifos + herbicide=diuron     11
#>       14                   insecticide=chlorpyrifos + herbicide=diuron     11
#>       30                   insecticide=chlorpyrifos + herbicide=diuron     11
#>       50                   insecticide=chlorpyrifos + herbicide=diuron     11
#>  overall                   insecticide=chlorpyrifos + herbicide=diuron     11
#>        7 insecticide=chlorpyrifos + herbicide=diuron + nutrients=added     11
#>       14 insecticide=chlorpyrifos + herbicide=diuron + nutrients=added     11
#>       30 insecticide=chlorpyrifos + herbicide=diuron + nutrients=added      0
#>       50 insecticide=chlorpyrifos + herbicide=diuron + nutrients=added     11
#>  overall insecticide=chlorpyrifos + herbicide=diuron + nutrients=added     11
#>  statistic df p_adj taxa_deviating        status
#>      20.00  1  0.31              0            ok
#>       9.51  1  0.58              0            ok
#>      11.40  1  0.58              0            ok
#>      20.70  1  0.31              0            ok
#>      65.30  4  0.43              0            ok
#>      17.10  1  0.36              0            ok
#>      13.80  1  0.36              0            ok
#>       2.90  1  0.88              0            ok
#>       9.12  1  0.61              0            ok
#>      42.50  4  0.51              0            ok
#>      21.70  1  0.31              0            ok
#>      25.20  1  0.31              0            ok
#>      16.80  1  0.31              0            ok
#>      15.90  1  0.31              0            ok
#>      75.00  4  0.38              0            ok
#>      10.20  1  0.43              0            ok
#>      10.40  1  0.43              0            ok
#>         NA NA    NA              0 not_estimable
#>      12.30  1  0.40              0            ok
#>      43.50  4  0.43              0            ok
#> taxa_deviating: taxa whose adjusted p-value (within the test) is below 0.05; see `$taxa`.
```

The powers of the taxa ranged from 1.22 to 1.7 (`$diagnostics$power`).
None of the 20 tests of the zooplankton community detected a deviation
from MU once the p-values were adjusted (smallest adjusted p = 0.31).

The additive null model can be tested on every taxon too:
`null_models = "AD_taxa"` adds the effects of the stressors on each
taxon (a model with an identity link and means that cannot be negative)
and expects a taxon that the sum of the effects eliminates to be absent,
the compositional null model of Thompson et al. (2018) that
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
applies to the properties. On day 7, when the insecticide and the
nutrients together left a total density far below what that model
expects:

``` r

zoo7 <- polazzo_zooplankton[polazzo_zooplankton$day == 7, ]
zoo7_design <- describe_design(zoo7, stressors, control, unit = "mesocosm")
zoo7_test <- test_community(zoo7, fitted, zoo7_design, family = "tweedie",
                            null_models = "AD_taxa", n_boot = 199, seed = 2021, quiet = TRUE)
zoo7_test
#> <must_community_test> 11 taxa; null model tested on every taxon: additive truncated at zero (AD_taxa)
#> Models: tweedie GLM for each taxon (identity link for AD_taxa); pit.trap resampling of whole units (199); p-values adjusted with BH; seed 2021
#> Statistic: AD_taxa, sum of drops in deviance scaled by the deviance of the null model
#> Tests of the community (4 rows):
#>                                                    combination n_taxa statistic
#>                             herbicide=diuron + nutrients=added     11      19.6
#>                     insecticide=chlorpyrifos + nutrients=added     11      18.9
#>                    insecticide=chlorpyrifos + herbicide=diuron     11      20.8
#>  insecticide=chlorpyrifos + herbicide=diuron + nutrients=added     11      22.7
#>  df p_adj taxa_deviating status
#>   1  0.10              0     ok
#>   1  0.11              0     ok
#>   1  0.11              0     ok
#>   1  0.10              0     ok
#> taxa_deviating: taxa whose adjusted p-value (within the test) is below 0.05; see `$taxa`.
```

For that pair the test of the community gave an adjusted p of 0.11.
*Polyarthra* and the nauplii, whose losses made the deviation of the
total density, ranked first and fourth of the 11 taxa by their
statistics (adjusted p within the test 0.18 and 0.72): the statistic
gives every taxon the same weight, whatever its density, so the losses
of two abundant taxa count no more than small deviations of rare ones.
The test of the community and the total density do not test the same
thing.

The test of the community answers a different question from
[`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md):
whether the community deviates, through any of its taxa, not how its
total or its richness change. Its models give every taxon the same
distribution and no random effects, unlike those of
[`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).

## Insecticide and heat

Hermann et al. (2024) used 24 outdoor mesocosms, four per combination of
a 2 x 3 factorial: imidacloprid (nominal 1 µg/L, applied on days 0, 14
and 28, or absent) and temperature (ambient; elevated, 4 °C above
ambient; or three heatwaves of 7 days, separated by 7 days at ambient
temperature). The temperature treatments lasted until day 42, and the
following six weeks were a recovery phase. The water temperature
measured in the evening shows the heatwaves, on days 3, 17 and 31:

``` r

evening <- hermann_water_quality[hermann_water_quality$time_of_day == "evening", ]
round(tapply(evening$water_temperature, list(evening$temperature, evening$day), mean), 1)
#>           -4    3   10   17   24   31   38   52   66   80
#> ambient   17 17.0 19.9 17.4 23.1 22.4 24.1 22.6 26.0 25.2
#> elevated  17 21.1 24.5 21.6 27.6 26.6 28.2 22.7 26.0 25.1
#> heatwaves 17 24.2 20.5 27.9 23.8 32.0 24.8 22.7 25.9 25.0
```

Temperature has three levels, so the design gives two contrast sets:
imidacloprid with elevated temperature and imidacloprid with heatwaves,
each against ambient temperature.

``` r

h_stressors <- c("imidacloprid", "temperature")
h_control <- c(imidacloprid = "absent", temperature = "ambient")
```

### Zooplankton

`hermann_zooplankton` has the density of each taxon and their total,
sampled the day before the first application (day -1, a baseline for
both stressors) and every two weeks after it, a few days after each
heatwave during the heat phase.

``` r

zoo_design <- describe_design(hermann_zooplankton, h_stressors, h_control,
                              unit = "mesocosm", time = "day", baseline = -1)
zoo_design$sets[, c("set_id", "stressors", "levels")]
#>   set_id                  stressors
#> 1    S01 imidacloprid x temperature
#> 2    S02 imidacloprid x temperature
#>                                         levels
#> 1  imidacloprid=applied | temperature=elevated
#> 2 imidacloprid=applied | temperature=heatwaves
zoo_fit <- fit_responses(hermann_zooplankton, "total_density", zoo_design,
                         residual_checks = FALSE, seed = 1, quiet = TRUE)
zoo_fit
#> <must_fit> 1 response(s); time structure: interaction; dispersion: common; random effects: (1 | .unit)
#> Residual checks: not run; seed: 1
#>   total_density: gamma_log (log link; continuous, detected), AIC 2287.3, n = 168, missing = 0, residual checks: not run
zoo_choice <- suggest(zoo_fit)
zoo_choice$null_models
#> [1] "AD" "MU" "DO"
```

A non-significant interaction is not evidence of additivity. To ask
whether the combination follows a null model, a margin is declared, here
generously: deviations smaller than half the density of the reference
combination are taken as negligible (`margin = 0.5`; see “Additive, or
only not detected?” in
[`vignette("must")`](https://pabloamadorc.github.io/must/articles/must.md)).

``` r

zoo_est <- estimate_interactions(zoo_fit, null_models = zoo_choice, n_sim = 4000,
                                 seed = 2024, margin = 0.5)
e <- zoo_est$estimates
# Effects of warming alone, as multiples of the density at ambient temperature
warming <- e[e$component == "single" & e$stressor %in% "temperature" &
               e$null_model == "MU" & e$time != "overall",
             c("time", "levels", "estimate", "lower", "upper", "p_adjusted")]
warming$levels <- sub(".*temperature=", "", warming$levels)
warming[c("estimate", "lower", "upper")] <- round(exp(warming[c("estimate", "lower", "upper")]), 2)
warming$p_adjusted <- signif(warming$p_adjusted, 2)
warming
#>     time    levels estimate lower upper p_adjusted
#> 7     10  elevated     0.32  0.13  0.78      0.058
#> 18    24  elevated     0.40  0.17  0.98      0.110
#> 29    38  elevated     0.91  0.38  2.19      1.000
#> 40    52  elevated     1.78  0.70  4.33      0.340
#> 51    66  elevated     0.98  0.41  2.39      1.000
#> 62    80  elevated     0.89  0.38  2.15      1.000
#> 84    10 heatwaves     0.30  0.12  0.74      0.058
#> 95    24 heatwaves     0.30  0.12  0.75      0.058
#> 106   38 heatwaves     0.35  0.14  0.86      0.064
#> 117   52 heatwaves     1.02  0.42  2.56      1.000
#> 128   66 heatwaves     0.99  0.41  2.36      1.000
#> 139   80 heatwaves     1.80  0.75  4.62      0.340
```

The heatwaves reduced the zooplankton to about a third of its density at
ambient temperature on the three samplings of the heat phase, and
elevated temperature on the first two; after the heat phase the
densities recovered. The intervals of those effects exclude no change,
but their adjusted p-values are just above 0.05: intervals are not
adjusted for the twelve sets and times, p-values are.

``` r

summary(zoo_est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (42, first 12 shown): (observed
#> - expected) / reference [95% interval], resolution (half-width of the
#> interval), conclusion and class (Piggott et al. 2015):
#>       response time                                 combination model
#>  total_density   10 imidacloprid=applied + temperature=elevated    AD
#>  total_density   10 imidacloprid=applied + temperature=elevated    MU
#>  total_density   10 imidacloprid=applied + temperature=elevated    DO
#>  total_density   24 imidacloprid=applied + temperature=elevated    AD
#>  total_density   24 imidacloprid=applied + temperature=elevated    MU
#>  total_density   24 imidacloprid=applied + temperature=elevated    DO
#>  total_density   38 imidacloprid=applied + temperature=elevated    AD
#>  total_density   38 imidacloprid=applied + temperature=elevated    MU
#>  total_density   38 imidacloprid=applied + temperature=elevated    DO
#>  total_density   52 imidacloprid=applied + temperature=elevated    AD
#>  total_density   52 imidacloprid=applied + temperature=elevated    MU
#>  total_density   52 imidacloprid=applied + temperature=elevated    DO
#>             relative resolution   conclusion class
#>    0.58 [-0.24, 1.1]       0.65 inconclusive    AD
#>   0.27 [-0.16, 0.77]       0.46 inconclusive    AD
#>   0.12 [-0.19, 0.57]       0.38 inconclusive      
#>   0.32 [-0.77, 0.87]       0.82 inconclusive    AD
#>   0.15 [-0.61, 0.55]       0.58 inconclusive    AD
#>  0.024 [-0.34, 0.44]       0.39 inconclusive      
#>    0.43 [-0.94, 1.4]        1.2 inconclusive    AD
#>     0.39 [-1.1, 1.3]        1.2 inconclusive    AD
#>   0.34 [-0.41, 0.63]       0.52 inconclusive      
#>     0.14 [-2.2, 1.9]        2.1 inconclusive    AD
#>         0.25 [-4, 2]          3 inconclusive    AD
#>      0.14 [-1, 0.62]       0.82 inconclusive      
#> 
#> Resolution: the intervals spanned +/-0.28 to 3 of the reference cell (median
#> 0.78); deviations smaller than this are detected in fewer than half of the
#> experiments like this one, and those detected are likely to be overestimated
#> (see design_analysis()).
#> 
#> Deviating / tested interactions by sampling time:
#>       response model estimand  10  24  38  52  66  80 overall
#>  total_density    AD      net 0/2 0/2 0/2 0/2 0/2 0/2     0/2
#>  total_density    MU      net 0/2 0/2 0/2 0/2 0/2 0/2     0/2
#>  total_density    DO      net 0/2 0/2 0/2 0/2 0/2 0/2     0/2
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>       response model   10   24   38   52   66   80 overall
#>  total_density    AD 2 AD 2 AD 2 AD 2 AD 2 AD 2 AD    2 AD
#>  total_density    MU 2 AD 2 AD 2 AD 2 AD 2 AD 2 AD    2 AD
#> 
#> Verdicts with an equivalence margin of +/-0.5 of the reference cell, deviation/negligible/equivalent/inconclusive:
#>       response model estimand      10      24      38      52      66      80
#>  total_density    AD      net 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2
#>  total_density    MU      net 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2
#>  total_density    DO      net 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2
#>  overall
#>  0/0/0/2
#>  0/0/0/2
#>  0/0/0/2
#> 
#> Agreement between null models (AD, MU, DO), robust/model-dependent/conflicting/none:
#>       response estimand      10      24      38      52      66      80 overall
#>  total_density      net 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2
#> 
#> Within the equivalence margin under every null model:
#>       response estimand 10 24 38 52 66 80 overall
#>  total_density      net  0  0  0  0  0  0       0
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
rel <- e[e$component == "interaction" & e$null_model == "MU" & e$time != "overall",
         c("time", "levels", "relative", "relative_lower", "relative_upper")]
rel$levels <- sub(".*temperature=", "", rel$levels)
rel[3:5] <- lapply(rel[3:5], round, 2)
rel
#>     time    levels relative relative_lower relative_upper
#> 10    10  elevated     0.27          -0.16           0.77
#> 21    24  elevated     0.15          -0.61           0.55
#> 32    38  elevated     0.39          -1.06           1.26
#> 43    52  elevated     0.25          -3.96           1.97
#> 54    66  elevated     0.03          -3.04           1.10
#> 65    80  elevated     0.29          -1.69           1.18
#> 87    10 heatwaves     0.81           0.26           2.04
#> 98    24 heatwaves     0.42          -0.10           1.07
#> 109   38 heatwaves     0.20          -0.35           0.60
#> 120   52 heatwaves     0.34          -2.17           1.49
#> 131   66 heatwaves    -0.20          -3.53           0.80
#> 142   80 heatwaves    -0.64          -5.22           0.37
```

No interaction deviates from any null model after the adjustment, and
none is equivalent either: every verdict is inconclusive. The relative
deviations under MU, (observed − expected) / reference, have intervals
far wider than ±0.5. With four mesocosms per combination and densities
this variable, the experiment cannot tell additivity from interactions
as large as the effects of the stressors themselves.

With `type = "time"`,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) follows each
set over the samplings: the effects of each stressor alone and the
expected and observed combined effects (top), and the interaction with
its class (bottom), here under MU:

``` r

plot(zoo_est, type = "time", null_model = "MU")
```

![](mesocosms_files/figure-html/zoo-time-1.png)![](mesocosms_files/figure-html/zoo-time-2.png)

### Chironomids

The larvae of the chironomids recorded in `hermann_macroinvertebrates`
(Chironomini, Orthocladiinae and Tanypodinae) are added into one count.
Macroinvertebrates were sampled a week before the first application (day
-7) and every two weeks after it.

``` r

macro_h <- hermann_macroinvertebrates
macro_h$chironomidae <- macro_h$chironomini + macro_h$orthocladiinae + macro_h$tanypodinae
chiro_design <- describe_design(macro_h, h_stressors, h_control, unit = "mesocosm",
                                time = "day", baseline = -7)
chiro_fit <- fit_responses(macro_h, "chironomidae", chiro_design, residual_checks = FALSE,
                           seed = 1, quiet = TRUE)
chiro_fit
#> <must_fit> 1 response(s); time structure: interaction; dispersion: common; random effects: (1 | .unit)
#> Residual checks: not run; seed: 1
#>   chironomidae: nbinom2 (log link; count, detected), AIC 1229.2, n = 168, missing = 0, residual checks: not run
chiro_est <- estimate_interactions(chiro_fit, null_models = suggest(chiro_fit),
                                   n_sim = 4000, seed = 2024)
summary(chiro_est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (42, first 12 shown): (observed
#> - expected) / reference [95% interval], resolution (half-width of the
#> interval), conclusion and class (Piggott et al. 2015):
#>      response time                                 combination model
#>  chironomidae    7 imidacloprid=applied + temperature=elevated    AD
#>  chironomidae    7 imidacloprid=applied + temperature=elevated    MU
#>  chironomidae    7 imidacloprid=applied + temperature=elevated    DO
#>  chironomidae   21 imidacloprid=applied + temperature=elevated    AD
#>  chironomidae   21 imidacloprid=applied + temperature=elevated    MU
#>  chironomidae   21 imidacloprid=applied + temperature=elevated    DO
#>  chironomidae   35 imidacloprid=applied + temperature=elevated    AD
#>  chironomidae   35 imidacloprid=applied + temperature=elevated    MU
#>  chironomidae   35 imidacloprid=applied + temperature=elevated    DO
#>  chironomidae   49 imidacloprid=applied + temperature=elevated    AD
#>  chironomidae   49 imidacloprid=applied + temperature=elevated    MU
#>  chironomidae   49 imidacloprid=applied + temperature=elevated    DO
#>             relative resolution   conclusion class
#>     0.21 [-2.3, 1.1]        1.7 inconclusive    AD
#>   0.037 [-2.8, 0.81]        1.8 inconclusive    AD
#>  -0.19 [-0.87, 0.53]        0.7 inconclusive      
#>       0.21 [-3.1, 2]        2.6 inconclusive    AD
#>     0.21 [-5.2, 1.8]        3.5 inconclusive    AD
#>     0.22 [-1.2, 0.7]       0.96 inconclusive      
#>     0.82 [-2.1, 3.6]        2.9 inconclusive    AD
#>       0.79 [-4, 3.4]        3.7 inconclusive    AD
#>    0.16 [-1.2, 0.76]       0.98 inconclusive      
#>   0.0028 [-4.2, 2.6]        3.4 inconclusive    AD
#>    -0.038 [-12, 2.5]          7 inconclusive    AD
#>   -0.13 [-2.1, 0.65]        1.4 inconclusive      
#> 
#> Resolution: the intervals spanned +/-0.59 to 32 of the reference cell (median
#> 2.6); deviations smaller than this are detected in fewer than half of the
#> experiments like this one, and those detected are likely to be overestimated
#> (see design_analysis()).
#> 
#> No equivalence margin: the relevance of the deviations was not assessed, and
#> 42 interaction(s) without a detected deviation are inconclusive (set `margin`
#> in estimate_interactions()); these data could show equivalence only within
#> margins of +/-2.9 or wider (median of `min_margin`).
#> 
#> Deviating / tested interactions by sampling time:
#>      response model estimand   7  21  35  49  63  77 overall
#>  chironomidae    AD      net 0/2 0/2 0/2 0/2 0/2 0/2     0/2
#>  chironomidae    MU      net 0/2 0/2 0/2 0/2 0/2 0/2     0/2
#>  chironomidae    DO      net 0/2 0/2 0/2 0/2 0/2 0/2     0/2
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>      response model    7   21   35   49   63   77 overall
#>  chironomidae    AD 2 AD 2 AD 2 AD 2 AD 2 AD 2 AD    2 AD
#>  chironomidae    MU 2 AD 2 AD 2 AD 2 AD 2 AD 2 AD    2 AD
#> 
#> Agreement between null models (AD, MU, DO), robust/model-dependent/conflicting/none:
#>      response estimand       7      21      35      49      63      77 overall
#>  chironomidae      net 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
before <- macro_h[macro_h$day == -7, ]
round(tapply(before$chironomidae, list(before$imidacloprid, before$temperature), mean), 1)
#>         ambient elevated heatwaves
#> absent     22.0      7.2       4.2
#> applied     7.8      9.5       2.8
```

Neither stressor alone has a detectable effect on the larvae, and no
interaction is detected. Before the treatments, the mesocosms assigned
to the control already held about three times as many larvae as most of
the others: with four mesocosms per combination, chance differences
among groups of mesocosms are as large as many treatment effects.

### Leaf litter decomposition

Leaf litter in coarse-mesh bags, open to macroinvertebrates, lost mass
by microbial decomposition and by macroinvertebrate feeding.
`mass_loss_percent` is the share of the initial 2 g that each bag lost;
one bag gained mass, and its percentage is missing in the source.

``` r

litter <- hermann_leaf_litter[hermann_leaf_litter$process == "macroinvertebrate feeding", ]
litter_design <- describe_design(litter, h_stressors, h_control, unit = "mesocosm",
                                 time = "day")
litter_fit <- fit_responses(litter, "mass_loss_percent", litter_design,
                            residual_checks = FALSE, seed = 1, quiet = TRUE)
litter_fit
#> <must_fit> 1 response(s); time structure: interaction; dispersion: common; random effects: (1 | .unit)
#> Residual checks: not run; seed: 1
#>   mass_loss_percent: lognormal (log link; continuous, detected), AIC 765.3, n = 119, missing = 1, residual checks: not run
litter_choice <- suggest(litter_fit)
litter_choice$models[, c("null_model", "status")]
#>   null_model   status
#> 1         AD possible
#> 2         MU excluded
#> 3         DO possible
#> 4        SAM excluded
#> 5         CA excluded
writeLines(strwrap(litter_choice$models$reason[litter_choice$models$null_model == "MU"], 80))
#> The multiplicative model needs mortality as the effect (step 5) or the sum of
#> the effects above the effect limit (step 6), but the effect is not mortality
#> and the sum of the effects does not exceed the effect limit.
```

Here the guidelines exclude the multiplicative model. The effects of the
stressors alone are far from the effect limit (no decomposition at all),
their sum never exceeds it, and the effect is not mortality: neither
step 5 nor step 6 of the guidelines, which lead to MU, is reached. The
null models suggested depend on the effects estimated for each response,
not only on what is known about the stressors.

``` r

litter_est <- estimate_interactions(litter_fit, null_models = litter_choice, n_sim = 4000,
                                    seed = 2024)
summary(litter_est)
#> Interactions: Krinsky-Robb simulation; small-sample correction; adjusted p-values (BH) below 0.05
#> 
#> Net interactions, in the order of the design (24, first 12 shown): (observed
#> - expected) / reference [95% interval], resolution (half-width of the
#> interval), conclusion and class (Piggott et al. 2015):
#>           response    time                                 combination model
#>  mass_loss_percent      11 imidacloprid=applied + temperature=elevated    AD
#>  mass_loss_percent      11 imidacloprid=applied + temperature=elevated    DO
#>  mass_loss_percent      25 imidacloprid=applied + temperature=elevated    AD
#>  mass_loss_percent      25 imidacloprid=applied + temperature=elevated    DO
#>  mass_loss_percent      39 imidacloprid=applied + temperature=elevated    AD
#>  mass_loss_percent      39 imidacloprid=applied + temperature=elevated    DO
#>  mass_loss_percent      53 imidacloprid=applied + temperature=elevated    AD
#>  mass_loss_percent      53 imidacloprid=applied + temperature=elevated    DO
#>  mass_loss_percent      81 imidacloprid=applied + temperature=elevated    AD
#>  mass_loss_percent      81 imidacloprid=applied + temperature=elevated    DO
#>  mass_loss_percent overall imidacloprid=applied + temperature=elevated    AD
#>  mass_loss_percent overall imidacloprid=applied + temperature=elevated    DO
#>               relative resolution   conclusion class
#>     0.15 [-0.87, 0.88]       0.87 inconclusive    AD
#>   0.0058 [-0.52, 0.39]       0.46 inconclusive      
#>       0.51 [-1.3, 1.9]        1.6 inconclusive    AD
#>     -0.25 [-1.5, 0.41]       0.93 inconclusive      
#>     -0.52 [-1.5, 0.18]       0.84 inconclusive    AD
#>    0.0058 [-0.6, 0.29]       0.45 inconclusive      
#>     -0.35 [-0.93, 0.1]       0.52 inconclusive    AD
#>  -0.39 [-0.62, -0.045]       0.29 inconclusive      
#>       0.77 [0.22, 1.2]       0.52 inconclusive    AD
#>    0.29 [-0.091, 0.55]       0.32 inconclusive      
#>     0.11 [-0.45, 0.55]        0.5 inconclusive    AD
#>   -0.067 [-0.38, 0.15]       0.27 inconclusive      
#> 
#> Resolution: the intervals spanned +/-0.25 to 2.2 of the reference cell
#> (median 0.52); deviations smaller than this are detected in fewer than half
#> of the experiments like this one, and those detected are likely to be
#> overestimated (see design_analysis()).
#> 
#> No equivalence margin: the relevance of the deviations was not assessed, and
#> 24 interaction(s) without a detected deviation are inconclusive (set `margin`
#> in estimate_interactions()); these data could show equivalence only within
#> margins of +/-0.59 or wider (median of `min_margin`).
#> 
#> Deviating / tested interactions by sampling time:
#>           response model estimand  11  25  39  53  81 overall
#>  mass_loss_percent    AD      net 0/2 0/2 0/2 0/2 0/2     0/2
#>  mass_loss_percent    DO      net 0/2 0/2 0/2 0/2 0/2     0/2
#> 
#> Classes of the net deviations (Piggott et al. 2015) by sampling time:
#>           response model   11   25   39   53   81 overall
#>  mass_loss_percent    AD 2 AD 2 AD 2 AD 2 AD 2 AD    2 AD
#> 
#> Agreement between null models (AD, DO), robust/model-dependent/conflicting/none:
#>           response estimand      11      25      39      53      81 overall
#>  mass_loss_percent      net 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2 0/0/0/2
#> 
#> Counts of boundary tests and of rows not estimated: `$interactions`; classes: `$classes`.
e <- litter_est$estimates
# Effects of warming alone on the mass lost, in percentage points
warming <- e[e$component == "single" & e$null_model == "AD" &
               e$stressor %in% "temperature" & e$time != "overall",
             c("time", "levels", "estimate", "lower", "upper", "p_adjusted")]
warming$levels <- sub(".*temperature=", "", warming$levels)
warming[c("estimate", "lower", "upper")] <- round(warming[c("estimate", "lower", "upper")], 1)
warming$p_adjusted <- signif(warming$p_adjusted, 2)
warming
#>    time    levels estimate lower upper p_adjusted
#> 2    11  elevated     -0.1  -6.1   5.9     0.9700
#> 8    25  elevated      4.5  -0.9  11.2     0.1800
#> 14   39  elevated      7.9   0.6  15.6     0.0990
#> 20   53  elevated     -1.1  -9.4   7.7     0.9700
#> 26   81  elevated      0.7  -6.8   8.4     0.9700
#> 38   11 heatwaves      5.0  -1.3  11.9     0.1800
#> 44   25 heatwaves     18.5  12.1  25.3     0.0025
#> 50   39 heatwaves     14.4   6.4  22.4     0.0050
#> 56   53 heatwaves     -0.5  -8.8   7.8     0.9700
#> 62   81 heatwaves     11.8   3.3  20.6     0.0220
```

The heatwaves increased the loss of mass by 12 to 18 percentage points
on the collections of days 25, 39 and 81, and no interaction with
imidacloprid is detected.

## Methods and decisions

[`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
writes the methods of each analysis from its objects. For the
zooplankton of Hermann et al. (2024), with its classes and the agreement
among null models:

``` r

zoo_report <- report_interactions(zoo_est, classes = classify_interactions(zoo_est),
                                  agreement = compare_null_models(zoo_est))
cat(zoo_report$methods, sep = "\n\n")
#> The experiment combined 2 stressors, imidacloprid (absent and applied, with absent as control) and temperature (ambient, elevated and heatwaves, with ambient as control), in a full factorial design (6 treatment combinations), with 4 experimental units (mesocosm) per combination, sampled at 7 times (day -1, 10, 24, 38, 52, 66 and 80). The sampling before the stressors were applied (day -1) was not tested. The design identified 2 contrast sets: 2 pairwise interactions.
#> 
#> The analysis was run with the R package must 0.5.0 (Amador Crespo & Rico 2026) in R 4.6.2 (R Core Team 2026). The response (total_density) was modelled with a generalized linear mixed model with one mean per treatment combination and sampling time (a cell-means model) and a random intercept for each mesocosm, fitted by maximum likelihood with glmmTMB 1.1.15.2 (Brooks et al. 2017). The error distribution was chosen among candidates suited to the values of the response (Gaussian (identity link), Gaussian (log link), Gamma (log link) and lognormal (log link)): the candidate that converged with a positive-definite Hessian and had the lowest AIC was selected. The model selected was Gamma (log link). For the inference, the selected model was refitted by restricted maximum likelihood (REML).
#> 
#> Each interaction was tested against simple addition (AD), the multiplicative model (MU) and dominance (DO). The null models were chosen with the guidelines of Schäfer & Piggott (2018), in which must adds two conditions: concentration addition requires that the stressors alone act in the same direction, and stress addition that none of them increases the response. The authors stated that the stressors do not act similarly, one of them acts specifically on physiology, the effect is not mortality and the stressor-effect relationships are not known. They did not state whether the distribution of sensitivities is known or how the sensitivities are correlated. The criteria that depend on the effects of the stressors alone (whether one effect reaches 90% of the effect limit, whether their sum exceeds the limit, whether a stressor alone increases the response and whether two act in opposite directions) were evaluated from the effects estimated by the models in each contrast set and sampling time, with 95% intervals; a criterion was not known when the interval spanned its threshold. Each criterion that was not known (or that differed among contrast sets) took each of its values, and every null model reached was kept.
#> 
#> Following Madge Pimentel et al. (2025), each interaction was computed from the means predicted by the model with the random effects at zero (post-estimation inference), as the deviation of the combination of stressors from the expectation of the null model, as a difference on the scale of the response (AD and DO) and as a difference on the log scale (MU). Uncertainty was obtained from 4,000 draws of the fixed effects from their estimated distribution (Krinsky & Robb 1986), which gave percentile intervals and two-sided p-values. To correct for small samples, the covariance came from the REML refit and the distributions were t, with the degrees of freedom given by the replication of the experimental units (18). Intervals were computed at the 95% level, and p-values were adjusted for the false discovery rate (Benjamini & Hochberg 1995) within each response, null model and estimate, across contrast sets and sampling times; effects averaged over the sampling times were tested and adjusted separately. Each interaction was also tested for equivalence with two one-sided tests (Schuirmann 1987) of whether its deviation relative to the response of the reference combination, (observed - expected) / reference, lay between -0.5 and 0.5; each test measured the signed distance of the means from the closest means at the bound, on a scale that stabilizes their variance (Anscombe 1948). Random numbers were generated with seed 2024.
#> 
#> Interactions were classified with the directional scheme of Piggott et al. (2015): each single, combined and interaction effect was coded as positive, negative or not significant from its adjusted p-value (alpha = 0.05), and each net interaction was classed as additive (no deviation detected), as a positive or negative synergism or as a positive or negative antagonism (their Table 1). Under MU, the classes compare the combination with the expectation of that null model rather than with the sum of the single effects, an adaptation of the scheme, which was defined for simple addition. Dominance, which does not predict the combination from the single effects, was not classified. Each class was reported with the magnitude of the net deviation, relative to the response of the reference combination, (observed - expected) / reference, and its 95% interval. With the equivalence margin, each net interaction was also a deviation, a negligible deviation (detected but within the margin), equivalent (no deviation detected and within the margin) or inconclusive. Across the null models compared (AD, MU and DO), an interaction was robust when every null model tested flagged a deviation with the same sign (adjusted p < 0.05), dependent on the null model when only some did, and conflicting when they flagged deviations of opposite sign. An interaction was robustly within the equivalence margin when it was within it (equivalent or negligible) under every null model tested.
zoo_report$decisions[!zoo_report$decisions$source %in% c("default", "recorded"),
                     c("decision", "value", "source")]
#>                                                                  decision
#> 1                                      Stressors and their control levels
#> 2                                                       Experimental unit
#> 3                                                           Sampling time
#> 4                             Samplings before the stressors were applied
#> 14                                            Residual checks with DHARMa
#> 15                                  Distribution selected (total_density)
#> 16                      The stressors act similarly (same mode of action)
#> 17                           One stressor acts specifically on physiology
#> 18                                                The effect is mortality
#> 19                              The stressor-effect relationship is known
#> 25 The effect of one stressor is close to the effect limit (at least 90%)
#> 26                  The sum of the effects compared with the effect limit
#> 27                                A stressor alone increases the response
#> 28                                  Stressors alone with opposite effects
#> 29                                                            Null models
#> 31                                             Number of simulation draws
#> 37                                                     Equivalence margin
#> 38                                                Seed of the simulations
#>                                                                 value
#> 1        imidacloprid (control absent), temperature (control ambient)
#> 2                                                            mesocosm
#> 3                                                                 day
#> 4                                                                  -1
#> 14                                                              FALSE
#> 15                                                   Gamma (log link)
#> 16                                                                 no
#> 17                                                                yes
#> 18                                                                 no
#> 19                                                                 no
#> 25                                                                 no
#> 26 varies (uncertain in 10, below in 2 of 12 contrast sets and times)
#> 27                                                                 no
#> 28                                                                 no
#> 29                                                         AD, MU, DO
#> 31                                                               4000
#> 37                                                                0.5
#> 38                                                               2024
#>                   source
#> 1                    set
#> 2                    set
#> 3                    set
#> 4                    set
#> 14                   set
#> 15                chosen
#> 16                   set
#> 17                   set
#> 18                   set
#> 19                   set
#> 25             estimated
#> 26             estimated
#> 27             estimated
#> 28             estimated
#> 29 suggest_null_models()
#> 31                   set
#> 37                   set
#> 38                   set
```

## What the two experiments show

- **Few interactions survive.** With three or four mesocosms per
  combination, several contrast sets and several samplings, few
  interactions remain significant once the p-values are adjusted.
  Averages over the samplings (`time = "overall"`) are more powerful, as
  for the herbicide and nutrients on the phytoplankton.
- **Not detected is not additive.** The tests of equivalence on the
  zooplankton of Hermann et al. (2024) were all inconclusive, even with
  a margin of half the reference density.
- **The null model decides some interactions.** The interaction of the
  two pesticides on the phytoplankton deviates only from dominance: only
  a mechanistic hypothesis about the correlation of the sensitivities
  can say whether it is an interaction.
- **The suggestion depends on the data.** Within the same experiment,
  the guidelines left AD, MU and DO for the zooplankton and only AD and
  DO for leaf litter decomposition, because the effects of the stressors
  alone differ between the responses.
- **Totals can hide sensitive taxa.** The total of the
  macroinvertebrates did not change while chlorpyrifos eliminated the
  mayfly *Cloeon*, whose interactions could not be measured on that day.
- **Communities need their own null model.** On the zooplankton of
  Polazzo & Rico (2021), the compositional model flagged a loss of
  density that the model of the total did not detect. The null models of
  the richness itself flagged a loss of taxa, but with three mesocosms
  per combination the compositional model could not say whether it
  exceeds what the effects on each taxon imply.

## References

Hermann, M., Polazzo, F., Cherta, L., Crettaz-Minaglia, M.,
García-Astillero, A., Peeters, E. T. H. M., Rico, A., & Van den Brink,
P. J. (2024). Combined stress of an insecticide and heatwaves or
elevated temperature induce community and food web effects in a
Mediterranean freshwater ecosystem. *Water Research*, 260, 121903.
<https://doi.org/10.1016/j.watres.2024.121903>. Data:
<https://doi.org/10.5281/zenodo.11520459> (CC BY 4.0).

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. <https://doi.org/10.1002/ece3.71959>

Piggott, J. J., Townsend, C. R., & Matthaei, C. D. (2015).
Reconceptualizing synergism and antagonism among multiple stressors.
*Ecology and Evolution*, 5(7), 1538–1547.
<https://doi.org/10.1002/ece3.1465>

Polazzo, F., & Rico, A. (2021). Effects of multiple stressors on the
dimensionality of ecological stability. *Ecology Letters*, 24(8),
1594–1606. <https://doi.org/10.1111/ele.13770>. Data:
<https://doi.org/10.5061/dryad.qfttdz0gt> (CC0 1.0).

Schäfer, R. B., & Piggott, J. J. (2018). Advancing understanding and
prediction in multiple stressor research through a mechanistic basis for
null models. *Global Change Biology*, 24(5), 1817–1826.
<https://doi.org/10.1111/gcb.14073>

Szöcs, E., Van den Brink, P. J., Lagadic, L., Caquet, T., Roucaute, M.,
Auber, A., Bayona, Y., Liess, M., Ebke, P., Ippolito, A., ter Braak, C.
J. F., Brock, T. C. M., & Schäfer, R. B. (2015). Analysing
chemical-induced changes in macroinvertebrate communities in aquatic
mesocosm experiments: a comparison of methods. *Ecotoxicology*, 24,
760–769. <https://doi.org/10.1007/s10646-015-1421-0>

Thompson, P. L., MacLennan, M. M., & Vinebrooke, R. D. (2018). An
improved null model for assessing the net effects of multiple stressors
on communities. *Global Change Biology*, 24(1), 517–525.
<https://doi.org/10.1111/gcb.13852>

Warton, D. I., Thibaut, L., & Wang, Y. A. (2017). The PIT-trap—A
“model-free” bootstrap procedure for inference about regression models
with discrete, multivariate responses. *PLoS ONE*, 12(7), e0181790.
<https://doi.org/10.1371/journal.pone.0181790>
