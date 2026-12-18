# Classify interactions (Piggott et al. 2015)

Codes the single, combined and interaction effects of each identifiable
contrast set as positive, negative or not significant, and assigns the
directional class of Piggott et al. (2015, Table 1) under the
simple-addition (AD), multiplicative (MU), Bliss independence (BL),
stress addition (SAM) and concentration addition (CA) null models.

## Usage

``` r
classify_interactions(x, alpha = 0.05)
```

## Arguments

- x:

  A `must_interactions` object from
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).

- alpha:

  Significance level applied to the adjusted p-values (`p_adjusted`).
  Default 0.05.

## Value

A data frame with one row per response, contrast set, sampling time and
null model: `response`, `context` and the `by` columns, `time`,
`set_id`, `order`, `stressors`, `levels`, `background`, `null_model`,
`scale`, `estimand` (`"net"`), `stressor_a`, `code_a`, `stressor_b`,
`code_b` (two-stressor sets only), `single_codes` (the code of every
single effect, `"salinity +; warming 0"`), `code_combined`,
`code_interaction` (`"+"`, `"-"`, `"0"`, or `"++"` / `"--"` for the
strong cases defined by Piggott et al.), `pattern`, `class` (`"AD"`,
`"+S"`, `"-S"`, `"+A"`, `"-A"`), `class_support` (the share of the
simulation draws that give the same class, see Details; `NA` for class
AD, for rows not classified, with `inference = "delta"` and for objects
made by earlier versions of must), `meaning`, `relative`,
`relative_lower` and `relative_upper` (the magnitude of the net
deviation, (observed - expected) / reference, and its interval, from
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)),
`resolution` and `min_margin` (the half-width of that interval and the
narrowest margin within which the deviation would be equivalent, from
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)),
`verdict` (with an equivalence `margin` in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md):
`"deviation"`, `"negligible"`, `"equivalent"` or `"inconclusive"`; `NA`
otherwise), `conclusion` (see Details), `borderline` (some adjusted
p-value used is within two Monte Carlo standard errors of `alpha`, so
that another seed could change the class), `shared` (the set shares
cells with other sets), `confounded` (the set is confounded with
differences among groups of units, see
[`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)),
`min_units`, `status` (`"ok"`, `"not_applicable"` or `"not_estimable"`)
and `reason`. The attribute `alpha` keeps the significance level, for
[`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md).

## Details

Each effect is coded `"0"` if its adjusted p-value is at least `alpha`,
and `"+"` or `"-"` after the sign of its estimate otherwise. A
significant interaction is coded `"++"` (`"--"`) when the combined
effect is larger (smaller) than every single effect, or when the
absolute interaction is larger than every absolute single effect (legend
of Table 1 in Piggott et al. 2015), comparing point estimates on the
scale of the null model. Table 1 then reduces to:

|             |                       |       |
|-------------|-----------------------|-------|
| Interaction | Single effects        | Class |
| `0`         | any                   | AD    |
| `++`        | any                   | +S    |
| `--`        | any                   | -S    |
| `+`         | none negative         | +S    |
| `+`         | at least one negative | -A    |
| `-`         | none positive         | -S    |
| `-`         | at least one positive | +A    |

Piggott et al. (2015) defined these classes for two stressors under the
additive null model. They considered the approach adaptable to the
multiplicative model, but advised against calling those deviations
synergisms or antagonisms. Their use with the other null models is
therefore an adaptation of this package, in line with Madge Pimentel et
al. (2025), who define synergism and antagonism relative to the
prediction of the null model tested: under MU, BL, SAM and CA, +S and -S
mean "more positive" or "more negative" than the expectation of that
null model, not than the sum of the single effects. Report them as such
("more negative than multiplicative"), not as synergism or antagonism in
the additive sense. The BL, SAM and CA classes are computed from the
relative effects (`w - 1`) and the interaction of each model; the
descriptive `rescaled_class` of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
is not used.

**Stability of the class.** The class rests on point estimates: the sign
of each significant effect and, for the strong cases, the comparison of
the combined effect with the single effects. `class_support` is the
share of the simulation draws of
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
in which the class is the same when, in each draw, every effect keeps
its significance at `alpha` but takes the sign of its draw, and the
strong cases compare the drawn values (averaged over times for the
overall rows). A support near 1 means that the class does not hinge on
these comparisons; a support near 0.5 means that a neighbouring class
(+S or -A, -S or +A) fits the data about as well. It is not the
probability that the class is true, and it leaves out the uncertainty of
the significance codes, which `borderline` flags. Report the class with
the magnitude of the deviation and its interval (`relative`,
`relative_lower`, `relative_upper` in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)),
which [`print()`](https://rdrr.io/r/base/print.html) and
[`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
show next to it: two interactions of the same class can differ by an
order of magnitude.

**Three or more stressors.** The net deviation of a set of k stressors
is the combined effect minus the sum of the k single effects (AD, or the
same on the log scale for MU), the comparison that Table 1 classifies;
the same rules are applied with k single effects. This generalization is
a design decision of this package: Piggott et al. (2015) define the
classes for two stressors. The pure k-way interaction is not classified.

**Verdicts.** With an equivalence margin, the net interaction gets a
verdict from its two adjusted p-values, both compared with `alpha`:
`"deviation"` (deviation detected, not equivalent), `"negligible"` (a
deviation detected but within the margin), `"equivalent"` (no deviation
detected and within the margin) or `"inconclusive"` (neither). The class
`"AD"` covers both `"equivalent"` and `"inconclusive"`: only the first
supports additivity (see "Equivalence" in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)).
Combinations with only zeros have no test of equivalence, so their
verdict is `"deviation"` or `"inconclusive"`. DO interactions get a
verdict too, although they have no class.

**Conclusion.** `conclusion` states what each tested net interaction
supports, next to its class and magnitude. With a `margin`, it is the
verdict (`"deviation"`, `"negligible deviation"`, `"equivalent"` or
`"inconclusive"`). Without one, a detected deviation is
`"deviation (relevance not assessed)"`, because nothing says whether its
size matters, and an interaction without a detected deviation is
`"inconclusive"`: with the few replicates of most experiments only large
deviations are detected (Burgess et al. 2022), so the absence of a
detected deviation does not show that the stressors combine as the null
model predicts. Declare the smallest deviation that matters as `margin`
in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
to tell these cases apart.

**Combinations with only zeros** (`status = "boundary"` in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md))
are classified from the sign of their estimate (which may be infinite
under MU) and their p-value.

## Assumptions

- AD means that no deviation from the null model was detected. It is not
  evidence of additivity: with few replicates most interactions will be
  classed AD. With a `margin`, `verdict` tells equivalent from
  inconclusive.

- The class of a set with `confounded = TRUE` may reflect differences
  among groups of units (rooms, blocks) as much as the stressors.

- The classification is defined for null models that predict the
  combination from the single effects (AD, MU, BL, SAM and CA). The
  dominance model gets `status = "not_applicable"`, as do rows of
  `"not_applicable"` estimates (see `sensitivity` in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)).

## References

Burgess, B. J., Jackson, M. C., & Murrell, D. J. (2022). Are experiment
sample sizes adequate to detect biologically important interactions
between multiple stressors? *Ecology and Evolution*, 12(9), e9289.
[doi:10.1002/ece3.9289](https://doi.org/10.1002/ece3.9289)

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. [doi:10.1002/ece3.71959](https://doi.org/10.1002/ece3.71959)

Piggott, J. J., Townsend, C. R., & Matthaei, C. D. (2015).
Reconceptualizing synergism and antagonism among multiple stressors.
*Ecology and Evolution*, 5(7), 1538–1547.
[doi:10.1002/ece3.1465](https://doi.org/10.1002/ece3.1465)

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
est <- estimate_interactions(fits, n_sim = 2000, seed = 1)
classify_interactions(est)
#>   response context time set_id order          stressors
#> 1    algae         <NA>    S01     2 salinity x warming
#>                        levels background null_model    scale estimand
#> 1 salinity=high | warming=yes                    AD response      net
#>   stressor_a code_a stressor_b code_b          single_codes code_combined
#> 1   salinity      -    warming      - salinity -; warming -             -
#>   code_interaction         pattern class class_support
#> 1                + a - | b - | i +    -A        0.9815
#>                                                            meaning  relative
#> 1 Combined effect less negative than the sum of the single effects 0.2462313
#>   relative_lower relative_upper resolution min_margin verdict
#> 1      0.0223784      0.4369642  0.2072929  0.4035234    <NA>
#>                           conclusion borderline shared confounded min_units
#> 1 deviation (relevance not assessed)      FALSE  FALSE      FALSE         5
#>   status reason
#> 1     ok       
```
