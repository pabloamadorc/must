# Package index

## Workflow

The steps of an analysis, in order: describe the design, fit the
responses, choose the null models, estimate and classify the
interactions (of each response, or on the properties of a community),
compare the null models, analyse the design, export the estimates and
report the methods and results.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  : Describe what a multiple-stressor design can identify
- [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  : Fit a GLMM to each response, choosing its error distribution
- [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md)
  : Suggest null models from what is known about the stressors
- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  : Estimate single, combined and interaction effects under null models
- [`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
  : Estimate non-additive effects on community properties
- [`test_community()`](https://pabloamadorc.github.io/must/reference/test_community.md)
  : Test the interactions of a community with multivariate GLMs
- [`summary(`*`<must_interactions>`*`)`](https://pabloamadorc.github.io/must/reference/must_interactions-methods.md)
  : Summarise estimated interactions
- [`plot(`*`<must_interactions>`*`)`](https://pabloamadorc.github.io/must/reference/plot.must_interactions.md)
  : Plot estimated interactions
- [`autoplot(`*`<must_interactions>`*`)`](https://pabloamadorc.github.io/must/reference/autoplot.must_interactions.md)
  : Plot estimated interactions with ggplot2
- [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  : Classify interactions (Piggott et al. 2015)
- [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md)
  : Agreement between null models on each interaction
- [`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md)
  : Design analysis of estimated interactions
- [`effect_sizes()`](https://pabloamadorc.github.io/must/reference/effect_sizes.md)
  : Interaction estimates for synthesis
- [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  : Report the methods, results and decisions of an analysis

## Gradients and response surfaces

Two stressors at many levels: smooth response surfaces (generalised
additive models) and the interaction under each null model at every
point, with simultaneous bands and classes.

- [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  : Fit response surfaces over two stressor gradients
- [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  : Estimate interactions over response surfaces
- [`plot(`*`<must_surfaces>`*`)`](https://pabloamadorc.github.io/must/reference/plot.must_surfaces.md)
  : Draw an interaction surface
- [`autoplot(`*`<must_surfaces>`*`)`](https://pabloamadorc.github.io/must/reference/autoplot.must_surfaces.md)
  : Draw interaction surfaces with ggplot2

## Planning an experiment

Resolution, power, type I error and exaggeration of a planned design,
from simulated experiments analysed with the same workflow, for
factorial and for gradient designs, and the number of units it needs.

- [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  : Simulate experiments to estimate power and type I error
- [`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md)
  : Plan the number of units of an experiment
- [`plot(`*`<must_plan>`*`)`](https://pabloamadorc.github.io/must/reference/plot.must_plan.md)
  : Plot the planning of the number of units
- [`plot(`*`<must_simulation>`*`)`](https://pabloamadorc.github.io/must/reference/plot.must_simulation.md)
  : Plot the rates of a simulated design
- [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
  : Simulate gradient experiments to estimate the power of response
  surfaces
- [`plot(`*`<must_surface_simulation>`*`)`](https://pabloamadorc.github.io/must/reference/plot.must_surface_simulation.md)
  : Draw the power of a simulated gradient design over its surface
- [`autoplot(`*`<must_simulation>`*`)`](https://pabloamadorc.github.io/must/reference/autoplot.must_simulation.md)
  [`autoplot(`*`<must_surface_simulation>`*`)`](https://pabloamadorc.github.io/must/reference/autoplot.must_simulation.md)
  : Plot simulated power with ggplot2

## Colours and themes

The palette of the plots, for other figures, and the theme of their
ggplot2 versions.

- [`must_palette()`](https://pabloamadorc.github.io/must/reference/must_palette.md)
  : Colours of the plots of must
- [`theme_must()`](https://pabloamadorc.github.io/must/reference/theme_must.md)
  : A ggplot2 theme for the plots of must

## Data: Polazzo & Rico (2021)

Outdoor mesocosms with an insecticide, a herbicide and nutrients
([`vignette("mesocosms")`](https://pabloamadorc.github.io/must/articles/mesocosms.md)).

- [`polazzo_macroinvertebrates`](https://pabloamadorc.github.io/must/reference/polazzo_macroinvertebrates.md)
  : Macroinvertebrates in a three-stressor mesocosm experiment
- [`polazzo_phytoplankton`](https://pabloamadorc.github.io/must/reference/polazzo_phytoplankton.md)
  : Phytoplankton in a three-stressor mesocosm experiment
- [`polazzo_zooplankton`](https://pabloamadorc.github.io/must/reference/polazzo_zooplankton.md)
  : Zooplankton in a three-stressor mesocosm experiment

## Data: Hermann et al. (2024)

Outdoor mesocosms with an insecticide and three temperature regimes
([`vignette("mesocosms")`](https://pabloamadorc.github.io/must/articles/mesocosms.md)).

- [`hermann_imidacloprid`](https://pabloamadorc.github.io/must/reference/hermann_imidacloprid.md)
  : Imidacloprid in the water of an insecticide and temperature mesocosm
  experiment
- [`hermann_leaf_litter`](https://pabloamadorc.github.io/must/reference/hermann_leaf_litter.md)
  : Leaf litter decomposition in an insecticide and temperature mesocosm
  experiment
- [`hermann_macroinvertebrates`](https://pabloamadorc.github.io/must/reference/hermann_macroinvertebrates.md)
  : Macroinvertebrates in an insecticide and temperature mesocosm
  experiment
- [`hermann_nutrients`](https://pabloamadorc.github.io/must/reference/hermann_nutrients.md)
  : Nutrients in an insecticide and temperature mesocosm experiment
- [`hermann_phytoplankton`](https://pabloamadorc.github.io/must/reference/hermann_phytoplankton.md)
  : Phytoplankton in an insecticide and temperature mesocosm experiment
- [`hermann_water_quality`](https://pabloamadorc.github.io/must/reference/hermann_water_quality.md)
  : Water quality in an insecticide and temperature mesocosm experiment
- [`hermann_zooplankton`](https://pabloamadorc.github.io/must/reference/hermann_zooplankton.md)
  : Zooplankton in an insecticide and temperature mesocosm experiment

## Data: case studies

Six published experiments with other designs, reanalysed in the case
studies.

- [`alba_arthropods`](https://pabloamadorc.github.io/must/reference/alba_arthropods.md)
  : Arthropods in a drought and plant invasion field experiment
- [`fuggle_biofilms`](https://pabloamadorc.github.io/must/reference/fuggle_biofilms.md)
  : Biofilm metabolism under salinisation and nutrient enrichment in two
  orders
- [`giesler_diatoms`](https://pabloamadorc.github.io/must/reference/giesler_diatoms.md)
  : Growth of two diatoms under temperature, photoperiod and microbiome
  removal
- [`hunn_invertebrates`](https://pabloamadorc.github.io/must/reference/hunn_invertebrates.md)
  : Stream invertebrates under CO2 enrichment, heatwaves, flow
  variability and fine sediment
- [`niboyet_denitrification`](https://pabloamadorc.github.io/must/reference/niboyet_denitrification.md)
  : Potential denitrification under five global changes
- [`vasquez_embryos`](https://pabloamadorc.github.io/must/reference/vasquez_embryos.md)
  : Development of horseshoe crab embryos under temperature, salinity
  and oxygen
