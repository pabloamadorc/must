# must

### Multiple Stressor Testing in R

**must** (*MUltiple Stressor Testing*) estimates how the effects of
multiple stressors combine in experiments, against the null models that
give “interaction” a meaning, and reports each interaction by its
magnitude.

## Workflow

The smallest deviation that matters is decided when the experiment is
planned, and the classification of the interactions comes last, as a
summary.

1.  **Plan before the experiment.** Declare the equivalence margin, the
    smallest deviation from the null model that matters, and choose the
    number of replicates with
    [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
    and
    [`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md)
    by the resolution, power and expected exaggeration of the design.
2.  **Choose the null models** with
    [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md)
    or from a mechanistic hypothesis (Schäfer & Piggott 2018; Madge
    Pimentel et al. 2025).
3.  **Describe the design and fit the models** with
    [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
    and
    [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).
4.  **Estimate the interactions** with
    `estimate_interactions(margin = ...)` and its default small-sample
    correction.
5.  **Report every interaction by its magnitude**: the relative
    deviation, (observed − expected) / reference, with its interval, the
    resolution of the experiment and the verdict, in
    [`print()`](https://rdrr.io/r/base/print.html),
    [`summary()`](https://rdrr.io/r/base/summary.html),
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
    [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md).
    [`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md)
    gives the power, the exaggeration and the probability of a wrong
    sign of the deviations detected (Gelman & Carlin 2014; Burgess et
    al. 2022).
6.  **Classify as a summary**: the class of Piggott et al. (2015), with
    its support, from
    [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md),
    always next to the magnitude.
7.  **Export every estimate**, detected or not, with its standard error
    for future syntheses, with
    [`effect_sizes()`](https://pabloamadorc.github.io/must/reference/effect_sizes.md).

## Installation

``` r

# install.packages("remotes")
remotes::install_github("pabloamadorc/must")
```

> **Status:** version 0.5.1, not yet on CRAN. The interface may still
> change.

## Learn more

The website, <https://pabloamadorc.github.io/must/>, has the help pages,
the vignettes and two articles of worked examples:

- [`vignette("must")`](https://pabloamadorc.github.io/must/articles/must.md):
  the workflow and the decisions behind it, step by step, on a mesocosm
  experiment.
- [`vignette("reporting")`](https://pabloamadorc.github.io/must/articles/reporting.md):
  planning an experiment by its resolution and reporting interactions by
  their magnitude.
- [`vignette("small-sample")`](https://pabloamadorc.github.io/must/articles/small-sample.md):
  the small-sample correction, compared with the asymptotic inference in
  simulated experiments.
- The [mesocosm
  experiments](https://pabloamadorc.github.io/must/articles/mesocosms.html):
  the whole workflow on the two mesocosm experiments whose data come
  with the package.
- The [case
  studies](https://pabloamadorc.github.io/must/articles/case-studies.html):
  six published experiments with other designs.

## Citation

`citation("must")` gives the reference of the package and of the
framework it follows.

## References

Burgess, B. J., Jackson, M. C., & Murrell, D. J. (2022). Are experiment
sample sizes adequate to detect biologically important interactions
between multiple stressors? *Ecology and Evolution*, 12(9), e9289.
<https://doi.org/10.1002/ece3.9289>

Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
type S (sign) and type M (magnitude) errors. *Perspectives on
Psychological Science*, 9(6), 641–651.
<https://doi.org/10.1177/1745691614551642>

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. <https://doi.org/10.1002/ece3.71959>

Piggott, J. J., Townsend, C. R., & Matthaei, C. D. (2015).
Reconceptualizing synergism and antagonism among multiple stressors.
*Ecology and Evolution*, 5(7), 1538–1547.
<https://doi.org/10.1002/ece3.1465>

Schäfer, R. B., & Piggott, J. J. (2018). Advancing understanding and
prediction in multiple stressor research through a mechanistic basis for
null models. *Global Change Biology*, 24(5), 1817–1826.
<https://doi.org/10.1111/gcb.14073>

## Funding

The development of must has been funded by:

- the ERAHUMED project, funded by the Talented Researcher Support
  Programme – PlanGenT (CIDEGENT/2020/043) of the Generalitat
  Valenciana;
- the STABLE project, grant PID2025-174099OB-I00 funded by
  MICIU/AEI/10.13039/501100011033 and by ERDF/EU;
- a 2025 Leonardo Grant for Scientific Research and Cultural Creation of
  the BBVA Foundation, awarded to Andreu Rico.

## License

MIT © Pablo Amador Crespo and Andreu Rico
