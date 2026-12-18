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

Outdoor mesocosms with an insecticide, a herbicide and nutrients,
analysed in the [worked
example](https://pabloamadorc.github.io/must/articles/mesocosms.md).

Polazzo, F., & Rico, A. (2021). Effects of multiple stressors on the
dimensionality of ecological stability. *Ecology Letters*, 24(8),
1594–1606. <https://doi.org/10.1111/ele.13770>. Data: Dryad,
<https://doi.org/10.5061/dryad.qfttdz0gt> (CC0 1.0).

- [`polazzo_macroinvertebrates`](https://pabloamadorc.github.io/must/reference/polazzo_macroinvertebrates.md)
  : Macroinvertebrates in a three-stressor mesocosm experiment
- [`polazzo_phytoplankton`](https://pabloamadorc.github.io/must/reference/polazzo_phytoplankton.md)
  : Phytoplankton in a three-stressor mesocosm experiment
- [`polazzo_zooplankton`](https://pabloamadorc.github.io/must/reference/polazzo_zooplankton.md)
  : Zooplankton in a three-stressor mesocosm experiment

## Data: Hermann et al. (2024)

Outdoor mesocosms with an insecticide and three temperature regimes,
analysed in the [worked
example](https://pabloamadorc.github.io/must/articles/mesocosms.md).

Hermann, M., Polazzo, F., Cherta, L., Crettaz-Minaglia, M.,
García-Astillero, A., Peeters, E. T. H. M., Rico, A., & Van den Brink,
P. J. (2024). Combined stress of an insecticide and heatwaves or
elevated temperature induce community and food web effects in a
Mediterranean freshwater ecosystem. *Water Research*, 260, 121903.
<https://doi.org/10.1016/j.watres.2024.121903>. Data: Zenodo,
<https://doi.org/10.5281/zenodo.11520459> (CC BY 4.0).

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

Six published experiments with other designs, reanalysed in the [case
studies](https://pabloamadorc.github.io/must/articles/case-studies.md).

### Alba et al. (2026)

Alba, C., Lucky, A., Fahey, C., Somarriba, G., Dunbar, M., Inman, W.,
Flory, S. L., & Angelini, C. (2026). Plant invasion overrides drought in
suppressing arthropod abundance and richness. *Oikos*, 2026(5), e11920.
<https://doi.org/10.1002/oik.11920>. Data: Dryad,
<https://doi.org/10.5061/dryad.02v6wwqhz> (CC0 1.0).

- [`alba_arthropods`](https://pabloamadorc.github.io/must/reference/alba_arthropods.md)
  : Arthropods in a drought and plant invasion field experiment

### Fuggle et al. (2025)

Fuggle, R., Matias, M. G., Mayer-Pinto, M., & Marzinelli, E. M. (2025).
Repetition and order of exposure to salinization and nutrient enrichment
drive freshwater microbial community responses. *Ecology*, 106(11),
e70260. <https://doi.org/10.1002/ecy.70260>. Data: Dryad,
<https://doi.org/10.5061/dryad.8pk0p2nz8> (CC0 1.0).

- [`fuggle_biofilms`](https://pabloamadorc.github.io/must/reference/fuggle_biofilms.md)
  : Biofilm metabolism under salinisation and nutrient enrichment in two
  orders

### Giesler et al. (2023)

Giesler, J. K., Harder, T., & Wohlrab, S. (2023). Microbiome and
photoperiod interactively determine thermal sensitivity of polar and
temperate diatoms. *Biology Letters*, 19(11), 20230151.
<https://doi.org/10.1098/rsbl.2023.0151>. Data: Dryad,
<https://doi.org/10.5061/dryad.x95x69pqf> (CC0 1.0).

- [`giesler_diatoms`](https://pabloamadorc.github.io/must/reference/giesler_diatoms.md)
  : Growth of two diatoms under temperature, photoperiod and microbiome
  removal

### Vasquez et al. (2017)

Vasquez, M. C., Brockmann, H. J., & Julian, D. (2017).
Between-population differences in multi-stressor tolerance during embryo
development in the American horseshoe crab, *Limulus polyphemus*.
*Estuaries and Coasts*, 40(5), 1487–1501.
<https://doi.org/10.1007/s12237-017-0218-1>. Data: Dryad,
<https://doi.org/10.5061/dryad.vs1r0> (CC0 1.0).

- [`vasquez_embryos`](https://pabloamadorc.github.io/must/reference/vasquez_embryos.md)
  : Development of horseshoe crab embryos under temperature, salinity
  and oxygen

### Hunn et al. (2024)

Hunn, J. G., Orr, J. A., Kelly, A.-M., Piggott, J. J., & Matthaei, C. D.
(2024). Individual and combined impacts of carbon dioxide enrichment,
heatwaves, flow velocity variability, and fine sediment deposition on
stream invertebrate communities. *Global Change Biology*, 30(5), e17336.
<https://doi.org/10.1111/gcb.17336>. Data: Zenodo,
<https://doi.org/10.5281/zenodo.11064543> (CC BY 4.0).

- [`hunn_invertebrates`](https://pabloamadorc.github.io/must/reference/hunn_invertebrates.md)
  : Stream invertebrates under CO2 enrichment, heatwaves, flow
  variability and fine sediment

### Niboyet et al. (2025)

Niboyet, A., Le Roux, X., Chiariello, N. R., Dijkstra, P., Field, C. B.,
& Hungate, B. A. (2025). Soil moisture and the number of simultaneous
stressors drive interactions among global changes on denitrification.
*Communications Earth & Environment*, 6, 704.
<https://doi.org/10.1038/s43247-025-02703-5>. Data: Zenodo,
<https://doi.org/10.5281/zenodo.16789113> (CC BY 4.0).

- [`niboyet_denitrification`](https://pabloamadorc.github.io/must/reference/niboyet_denitrification.md)
  : Potential denitrification under five global changes
