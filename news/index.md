# Changelog

## must 0.5.1

The version prepared for its submission to CRAN.

- `citation("must")`, `CITATION.cff` and the methods written by
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  cite the package as Amador & Rico (2026).

- Column names with backslashes or backticks are kept as they are in the
  model formulas: before, a backslash could change the name of a column.

- A design describes every row of its data.
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  and the other functions that take a design stop if rows were added or
  removed, also when they repeat the labels of other rows, as the
  replicates of a design without `unit` do; before, such rows went
  unnoticed. Designs saved with earlier versions still work with their
  own data.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  rejects the names and levels that contain the separators of its
  labels, which could merge two treatments or split a stressor in two:
  carriage returns in the design columns, `" x "` and `"="` in stressor
  names, and `" | "` and `" || "` in the names and levels of the
  stressor and `by` columns. It also rejects a sampling time named
  `"overall"`, the label of the estimates averaged over times. The error
  names the column and the levels to recode.

- The main example of
  [`autoplot.must_interactions()`](https://pabloamadorc.github.io/must/reference/autoplot.must_interactions.md)
  fits a linear model and runs in a couple of seconds; the extended
  example fits and plots two responses with
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).

- The worked example on the two mesocosm experiments is an article of
  the website
  (<https://pabloamadorc.github.io/must/articles/mesocosms.html>)
  instead of a vignette, so that checking the package takes less time.

- `inst/COPYRIGHTS` gives the licences (CC0 1.0 and CC BY 4.0) and the
  attribution of the bundled data, which keep their own licences, and
  the `Copyright` field of `DESCRIPTION` points to it.

- The title of the package in `DESCRIPTION` is *Multiple Stressor
  Testing*.

- The tests need testthat 3.2.0 or later.

## must 0.5.0

- Magnitude first. With few replicates, only large deviations are
  detected, and the deviations detected overestimate the true ones (the
  type M and type S errors of Gelman & Carlin 2014; Burgess et
  al. 2022). The outputs of must now lead with the magnitude of every
  interaction, and the workflow starts with the planning of the
  experiment:

  - [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
    gives, for every interaction, the standard error of its relative
    deviation (`relative_se`), the resolution of the experiment
    (`resolution`, the half-width of the interval: a deviation that
    large is detected in about half of the experiments like this one)
    and the narrowest equivalence margin that the interaction would meet
    (`min_margin`, the bound of the 1 - 2 alpha interval farthest from
    zero), as does
    [`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md).
    [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
    carries `resolution` and `min_margin` too.
  - [`summary()`](https://rdrr.io/r/base/summary.html) lists every net
    interaction tested, in the order of the design, by its relative
    deviation and interval, resolution, conclusion and class, before the
    counts; it no longer lists the largest detected deviations first.
    [`print()`](https://rdrr.io/r/base/print.html) adds the resolution
    of each net deviation.
  - [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
    [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html):
    with an equivalence margin, the interactions of
    `type = "interactions"` and `"models"` show their verdict (filled
    when a deviation is detected, square when it lies within the
    margin), and the plots on the relative scale draw the margin as a
    band.
  - New
    [`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md):
    the power, the expected exaggeration and the share of detections
    with the wrong sign of each interaction, for a plausible true
    deviation (by default the margin).
  - New
    [`effect_sizes()`](https://pabloamadorc.github.io/must/reference/effect_sizes.md):
    every interaction, detected or not, with its relative deviation and
    sampling variance (`yi`, `vi`) for meta-analysis, and intervals of
    the detected interactions adjusted for their selection (false
    coverage-statement rate, Benjamini & Yekutieli 2005).
  - New
    [`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md):
    [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
    for several numbers of units per treatment combination, with the
    fewest units that reach a target resolution.
    [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
    gives the median `resolution` and, among the interactions detected,
    their `exaggeration` and `wrong_sign`.
  - [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
    also writes the results, every net interaction by its magnitude
    (`results`, summarised above `max_listed` interactions per response
    and null model), and a checklist of what the report of the
    experiment should give (`checklist`).
  - `small_sample_correction.R` adds the resolution and the magnitude of
    the detected interactions: with three units per combination and the
    correction, an interaction had to be 47–102% of the control mean to
    be detected in half of the experiments (Gaussian, gamma and negative
    binomial responses with a control mean of 50), and detected
    interactions of 15% and 30% of the control were on average 5.3 and
    3.0 times too large.
  - New
    [`vignette("reporting")`](https://pabloamadorc.github.io/must/articles/reporting.md),
    from the planning of an experiment to the report of its interactions
    by their magnitude. The README now gives the workflow only, and the
    table of null models and the record of the checks moved to
    [`vignette("must")`](https://pabloamadorc.github.io/must/articles/must.md).

- New vignette,
  [`vignette("small-sample")`](https://pabloamadorc.github.io/must/articles/small-sample.md),
  on the small-sample correction. On simulated 2 x 2 factorials with 3
  to 10 units per combination, it compares the default
  `correction = "small_sample"` with the asymptotic inference of Madge
  Pimentel et al. (2025), `correction = "none"`, on the same
  experiments: type I error, power, power at equal type I error,
  coverage and width of the intervals. With three units the asymptotic
  tests rejected a true null model in 9–17% of the experiments and the
  corrected ones in 1–7%, and at equal type I error both detected the
  same interactions. Its script, `small_sample_correction.R`, and the
  results are installed in
  `system.file("simulations", package = "must")`.

- The package is now titled *Multiple Stressor Testing in R*, which its
  name abbreviates (*MUltiple Stressor Testing*).

- [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  reports each class with what it rests on: `class_support`, the share
  of the simulation draws that give the same class when every effect
  keeps its significance but takes the sign of its draw (the stability
  of the labels of Piggott et al. 2015, which compare point estimates);
  the relative deviation of the net interaction with its interval
  (`relative`, `relative_lower`, `relative_upper`); and a `conclusion`:
  with an equivalence margin, the verdict, and without one, a deviation
  whose relevance was not assessed or an inconclusive result, since a
  deviation that is not detected is not evidence of additivity (Burgess
  et al. 2022).
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  and
  [`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
  keep the joint signs of the draws for this in
  `diagnostics$class_draws`.
  [`print()`](https://rdrr.io/r/base/print.html) now lists every net
  deviation with its class, support, magnitude and conclusion,
  [`summary()`](https://rdrr.io/r/base/summary.html) every one tested
  (in `$deviations`), and
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  describes them in the methods, with the adaptations of the classes to
  null models other than simple addition.

- The documentation separates the calibration of a null model (its type
  I error when the data follow it) from its mismatch with other
  mechanisms without interaction, presents simple addition as the
  default reference rather than as the null model that suits any
  experiment, states what the correlation of sensitivities means for
  continuous responses (Madge Pimentel et al. 2025), and recommends
  sensitivity analyses for the stress addition model (`sam_shape`,
  fitted by Liess et al. 2016 to 23 pairs of studies) and the curves of
  concentration addition.

- A new simulation, `workflow_calibration.R` in
  `system.file("simulations", package = "must")`, repeats the whole
  analysis (the choice of the distribution, the fit, the small-sample
  correction and the inference) over counts, sparse counts, continuous
  responses and survival in 2 x 2 factorials with three or six units per
  combination; its results are installed with it. Under its own
  mechanism each null model rejected in 0.6–10% of the experiments at
  the 5% level, with intervals covering the true interaction in 90–99%:
  at most 6% for dominance, stress addition and survival, but 9–10% for
  simple addition with continuous responses and 6.5–8.5% for simple
  addition, the multiplicative model and Bliss independence with counts
  and six units. Off their own mechanism, simple addition flagged the
  fewest deviations (21%, against 33–43% for the others). Stress
  addition could not be tested in 18–40% of the experiments with counts
  or continuous responses.

- Resamples that cannot be fitted are left out of the resampling tests
  instead of counting as resamples below the observed statistic; with
  more than 5% of them lost, the test gives no p-value. The same limit
  applies to community draws that are not finite, and the Monte Carlo
  errors count the resamples and draws actually used.

- Stress addition is no longer applied where a stressor alone raises the
  response on a surface
  ([`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)),
  and the simulated truths of
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  respect the domain of each null model; `truth = "SAM"` needs stressors
  that reduce the response.

- Names that start with a dot, names of output columns and repeated
  column names are rejected in the data and the roles of the design, and
  a design is checked against the structure of the data it is used with
  (units, times and groups of each treatment combination).

- Models fitted outside must match numeric doses exactly before any
  tolerance; a response observed in a single treatment combination fails
  alone in
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md);
  the boundary probabilities of the negative binomial reach their
  Poisson limit; a quasi family given alone to
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  is used without AIC;
  [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md)
  counts the sets that concentration addition estimates from curves; and
  the interactions of
  [`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
  carry their relative deviations, which `plot(type = "models")` needs.

- The plots of estimated and simulated surfaces no longer warn on a flat
  surface, such as a power surface without detections: contour lines are
  drawn only at levels within the range of the surface.

- The ggplot2 versions of the plots write `adjusted p >= 0.05` in their
  legends, as [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  does: the [`pdf()`](https://rdrr.io/r/grDevices/pdf.html) device
  cannot draw the greater-than-or-equal sign, and replaced it with a
  warning when a plot was saved as PDF. The heat maps of surfaces no
  longer warn of an unknown `key_glyph` parameter with ggplot2 3.5.0.

- must needs glmmTMB 1.1.10 or later. DHARMa simulates the residuals of
  glmmTMB models conditional on their random effects with a function
  that earlier versions of glmmTMB do not export, so the residual checks
  of
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  failed for every model.

- New
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  methods draw the plots of estimated interactions, surfaces and
  simulations with ggplot2 (in Suggests, version 3.5.0 or later), as
  objects that can be modified, combined and saved. Several responses,
  sets, sampling times, `by` groups, null models or simulated deviations
  become panels of one figure
  ([`facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)),
  so that one figure can show a whole experiment; responses keep their
  own axes, since their units differ. The new
  [`theme_must()`](https://pabloamadorc.github.io/must/reference/theme_must.md)
  is their theme:
  [`theme_classic()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
  with each panel boxed by axes on its four sides, strips in light grey
  with a black border, and the legends at the bottom.

- The plots have a palette of their own, from six tones (blue, teal,
  mint, sand, orange and brick red) in a categorical, a metric (mint and
  sand darkened to show on white), a diverging and a sequential version,
  which
  [`must_palette()`](https://pabloamadorc.github.io/must/reference/must_palette.md)
  returns for use in other figures. The null models, the stressors
  alone, the interactions and the classes keep their colours in every
  plot; interactions over a surface follow the diverging ramp (brick red
  for negative values, blue for positive ones) and power the sequential
  one. Every [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method gains `palette`, which also takes a palette of
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)
  (such as `"viridis"`), a vector of colours or a function, and the
  option `must.palette` sets it for a whole session.

- New
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  and
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  analyse two stressors applied along gradients (many levels, few or no
  replicates per combination). Each response gets a generalised additive
  model fitted with mgcv, a smooth of each stressor plus a smooth of
  their interaction (`s(x1) + s(x2) + ti(x1, x2)`), one surface per `by`
  group and sampling time after the baseline, with random intercepts for
  repeated samplings of the units and for random groups. As in
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md),
  the distribution is chosen among candidates that suit the values of
  the response by convergence, the DHARMa residual checks (from
  responses simulated from each fitted candidate) and AIC; a smooth
  whose basis proves too small
  ([`mgcv::k.check()`](https://rdrr.io/pkg/mgcv/man/k.check.html): a
  k-index below 1 with p \< 0.05 and almost all its degrees of freedom
  used) gets a larger basis, up to the number of levels of its stressor,
  and the model is refitted (`adapt_k`).
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  then estimates, at every point of a grid over the two gradients, the
  interaction under the simple addition, multiplicative, Bliss
  independence, dominance and stress addition models, from the fitted
  means of the control, of each stressor alone and of their combination,
  with the formulas of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md).
  Inference is simultaneous over the surface: the coefficients are drawn
  from their posterior with the covariance corrected for smoothing
  parameter uncertainty, and a band from the largest standardized
  deviation over the points marks the regions where an interaction is
  detected, with a global test of no interaction anywhere. Each point
  also gets the class of Piggott et al. (2015) and, with an equivalence
  margin, a verdict; surfaces at several times are averaged, and
  responses whose increase means sensitivity are analysed through their
  complement. Points of the grid beyond the region that the design
  covers (farther from every observed combination than any point inside
  their convex hull) are left out, so that a complete grid or a Latin
  hypercube is kept whole and an untested corner is not.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  interaction as a heat map with isolines (as `gratia::draw()` does for
  smooths), outlining the regions where it was detected, the relative
  deviation, or the map of classes. By default the interaction smooth is
  penalized towards a product of linear trends of the two stressors
  (`interaction = "smooth"`), which detects interactions more often but
  can mark regions somewhat larger than the true ones, towards the
  controls; `interaction = "shrink"` penalizes it towards no interaction
  on the scale of the link, which in simulations kept the detected
  regions within the true ones at the cost of power when the null model
  is the one of that scale (the multiplicative model with a log link).
  Under other null models it finds interactions that do not exist (in
  simulations with weak effects, a quarter of the experiments under
  simple addition with a log link), and
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md)
  warns. mgcv moves from Suggests to Imports.

- New
  [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
  estimates the power of a planned gradient design: it simulates
  experiments from effects of the stressors alone given as functions of
  the dose, a null model and a deviation that changes smoothly over the
  surface (by default proportional to the product of the single
  effects), analyses each one with
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  and
  [`estimate_surfaces()`](https://pabloamadorc.github.io/must/reference/estimate_surfaces.md),
  and returns how often an interaction was detected somewhere on each
  surface, the share of the surface detected, how often it was detected
  where the true interaction is zero or of the other sign, the coverage
  of the simultaneous bands and a map of power at every point of the
  grid, which [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  recognises two numeric stressors spread over many levels or
  combinations (an unreplicated grid, a Latin hypercube with control
  units and each stressor alone) as gradients for
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md):
  one check says so, the checks of a factorial analysis that do not
  apply are left out, and a stressor never observed alone is a warning.
  Two such gradients may lack control units (a Latin hypercube): the
  check says that only local interactions can be estimated, and a
  control written otherwise than in the data (`"0.0"` for 0) is that
  level.
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  and
  [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
  accept designs whose only problem is the lack of contrast sets for a
  factorial analysis, and
  [`fit_surfaces()`](https://pabloamadorc.github.io/must/reference/fit_surfaces.md)
  refuses units that receive more than one treatment combination.

- `estimate_surfaces(type = "local")` estimates the local interaction of
  Madge Pimentel et al. (2025) at every point of the surface: with the
  point as the control and a small increase of each stressor as its
  stress, the cross derivative of the surface on the scale of the null
  model (the response under the simple addition model, its logarithm
  under the multiplicative one), with the same simultaneous bands,
  classes from the local slopes of each stressor, and its average over
  the observations with an interval. It needs neither the control nor
  each stressor alone, so a Latin hypercube without control units can be
  analysed; the net deviations (`type = "net"`, the default) refuse such
  a design.
  [`simulate_surfaces()`](https://pabloamadorc.github.io/must/reference/simulate_surfaces.md)
  simulates local interactions with
  `estimate_args = list(type = "local")` and reports the type I error,
  power and coverage of their average too.

- New
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  estimates, before an experiment, the power and the type I error of a
  planned design. It simulates experiments with the treatment
  combinations, replication and sampling times of the design, from
  effects of the stressors alone that you set, a null model by which
  they combine and a deviation from it, and analyses each experiment
  with
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  and
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md),
  as the real data would be. For each contrast set, sampling time (and
  the average over times) and null model it returns how often an
  interaction was detected, with its Monte Carlo error, the true
  interaction computed from the true means (so that a rate is a type I
  error when that interaction is zero and a power otherwise), the bias
  and coverage of the estimates and, with an equivalence margin, how
  often each verdict was reached. The control mean and the effects can
  change with the sampling time and the `by` group (a stressor acts only
  after its baseline times), `deviation_weights` sets which
  combinations, times and groups deviate and by how much (for example,
  only the three-stressor combination), and `time_correlation` makes the
  random effects of the units autoregressive over time. The responses
  can be Gaussian, Poisson, negative binomial, gamma, lognormal,
  Tweedie, binomial or beta-binomial, with random intercepts for units
  and groups of units; effects given as functions of the dose also
  simulate concentration addition and ray designs. With
  `sensitivity = TRUE`, an increase in the response means sensitivity:
  proportions such as mortality are simulated from the null models of
  their complement (survival) and analysed with `sensitivity`, as
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  does, and other responses are simulated and analysed under the
  additive null model. `cores` analyses batches of experiments in
  parallel R processes, with the same results as one.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  rate against the simulated deviation for each null model. In 2 x 2
  Gaussian experiments its rates agreed with the power of the exact t
  test, also for the average over two sampling times of the same units.

- The residual checks need DHARMa 0.5.1 or later, which corrected the
  dispersion test of binomial responses with several trials. In
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  the residuals are simulated conditional on the fitted random effects,
  the default of DHARMa since 0.5.0, now set explicitly so that the
  checks do not depend on the version installed. Random effects whose
  values each rest on a single observation, such as an `ar1()` term over
  the times of units sampled once at each time, are simulated anew
  instead: conditional on them, three in four correct Gaussian models
  with first-order autoregressive errors failed the checks in
  simulations, and none when that term was simulated anew.
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  with `residual_checks = TRUE` checks that DHARMa is installed before
  simulating.

- Concentration addition is computed about three times faster: its
  expectation is found from a bracket by the ITP method instead of by
  bisection, the dose-response curves of the stressors alone stop
  iterating each simulation draw once it has converged, and the
  expectation is computed once for the interaction, the expected
  combined effect and the relative deviation. The estimates agree with
  those of the previous computation to within 1e-7.

- Concentration addition (CA) and Bliss independence (BL) can now be
  estimated for mixtures without each stressor tested alone at its dose,
  as in ray designs (fixed-ratio mixtures at several total doses): with
  numeric doses and at least two doses of each stressor tested alone,
  the expectation comes from dose-response curves fitted to the doses of
  each stressor alone. AD, MU, DO and SAM still compare observed cells,
  so they analyse only the mixtures whose doses were also tested alone.
  The new column `expected_from` of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  says whether the expectation of each row came from the cells
  (`"cells"`) or from the curves (`"curves"`, always for CA), and the
  note `"curve_extrapolated"` marks the rows that evaluate a curve
  outside the doses tested alone. In the acifluorfen and diquat mixtures
  of the `acidiq` data of drc, the CA expectations of must agreed with
  those from drc’s curves, and both analyses found antagonism.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  recognises ray designs: `rays` lists the fixed-ratio mixtures, with
  how many of their doses every null model can analyse and how many only
  CA and BL; `sets` gains `curve_identifiable` and `ray`. In a ray
  design the absent combinations of the levels are no longer reported as
  missing, and a design whose mixtures only the curves can analyse is no
  longer a problem for
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md).

- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  has a new `curve` argument for those curves: the two-parameter
  log-logistic (default, as before), the log-logistic with a lower
  limit, and the Weibull curve with and without a lower limit. The
  curves with a lower limit suit responses that level off above zero at
  high doses, such as the growth of *Lemna*, where the two-parameter
  curve, which falls to zero, makes CA expect too little and report
  spurious antagonism.

- The curves are fitted once for all the contrast sets that share them,
  so CA is much faster in designs with many mixtures.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  with a vector of colours (or a function) in `palette`: the interaction
  took the colour of the second stressor alone, so that both looked
  alike in `type = "time"`. The interaction now takes the sixth colour
  of the vector (the last one, if there are fewer) and the stressors
  alone the colours before it; palettes of
  [`hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html) keep their
  colours.

- `autoplot(type = "time")`: the name of the upper panels, “Effects
  relative to the reference”, is drawn on two lines, so that it is no
  longer cut in figures less than about 5.5 inches tall.

## must 0.4.0

- New
  [`estimate_community()`](https://pabloamadorc.github.io/must/reference/estimate_community.md)
  estimates the effects of the stressors on two properties of a
  community, the total abundance (or biomass) of its taxa and their
  richness (the expected number of taxa found in a sample), from the
  models that
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  fits to each taxon. The combined effect is compared with four null
  models: the compositional null model of Thompson et al. (2018), which
  adds the effects of the stressors on each taxon (`"AD_taxa"`), its
  multiplicative version (`"MU_taxa"`), and the additive (`"AD"`) and
  multiplicative (`"MU"`) null models applied to the property itself.
  Effects are relative changes from the reference cell, with percentile
  intervals and p-values from simulation draws of every taxon’s model;
  the draws of the taxa are correlated through the correlation of their
  residuals, shrunk towards zero (Schäfer & Strimmer 2005). Under the
  compositional additive model the richness is not estimated when
  whether some taxon would persist is too uncertain, because its tests
  then reject true null models too often. The result works with
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md),
  [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html);
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  does not describe it yet.

- New
  [`test_community()`](https://pabloamadorc.github.io/must/reference/test_community.md)
  tests a null model on every taxon of a community at once, as the
  multivariate generalised linear models of Szöcs et al.

  2015. do: a model of each taxon with and without the interaction of
        the stressors of each contrast set, the sum of their statistics
        as the test of the community, and p-values from resampling whole
        experimental units under the null model. The null models are the
        multiplicative one (`"MU"`, a log link) and the additive one
        truncated at zero where the stressors eliminate a taxon
        (`"AD_taxa"`, an identity link; Thompson et al. 2018). Counts
        are modelled with negative binomial (or Poisson) models, with
        package mvabund (now suggested) under MU, and with the sampling
        effort of each sample as an offset (`effort`) when densities
        come from counts; densities or biomass without counts, with
        Tweedie models (`family = "tweedie"`). It also gives the net
        interaction of each taxon, with p-values adjusted across taxa.

- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  has a new `inference = "resampling"` for the net interactions under AD
  and MU of the responses of
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md):
  a GLM of the family of each fitted model under the null model (an
  identity link for AD, with means kept non-negative; a log link for MU)
  against one mean per cell, with p-values from resampling whole
  experimental units with the PIT-trap (Warton et al. 2017). The
  estimates and intervals stay those of the post-estimation inference,
  and
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  describes the tests.

- [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md)
  also says whether each interaction is within the equivalence margin
  under every null model compared (`n_equivalent` and `equivalence`,
  with a `margin` in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)):
  a robust equivalence means that the conclusion of additivity, or of a
  negligible interaction, does not depend on the null model.
  [`summary()`](https://rdrr.io/r/base/summary.html) counts them
  (`n_robust_equivalent`) and
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  describes them.

- Under the multiplicative null model (MU), simulated means that are not
  positive, which identity links allow (as in the Gaussian models of
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)),
  are taken as zero, whose logarithm is `-Inf`: the response eliminated
  in that draw. Before, a single such draw out of thousands left the
  interaction `"not_estimable"`: in simulated 2 x 2 experiments with
  Gaussian responses and four units per combination, from 15% to 95% of
  the experiments, depending on how close to zero the means were. With
  the change the tests kept their nominal error (4.4–4.6% false
  rejections at the 5% level) and the intervals covered the true
  interaction in 94–96% of the experiments, although they can be
  unbounded. Draws in which the interaction is undefined are left out,
  and the row is `"not_estimable"` when they are more than 5% of the
  draws.

- [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  selects the binomial for responses with `trials` only when the
  beta-binomial does not converge, as it already did with the Poisson
  and the negative binomial for counts. With moderately overdispersed
  survival and four units per combination, choosing between them by AIC
  selected the binomial in three of five simulated experiments, and the
  tests of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  rejected true hypotheses in up to 9.6% of the experiments at the 5%
  level (6.4% with the new rule).
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  describes the rule.

- [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  keeps the data row, experimental unit and treatment combination of
  each observation of a model (`observations`).

- Combinations with only zeros are also tested under negative binomial
  models with a variance proportional to the mean (NB1,
  [`glmmTMB::nbinom1()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html)),
  the likelihood counterpart of the quasi-Poisson model that Szöcs &
  Schäfer

  2015. recommend for counts. NB1 is not a default candidate of
        [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md):
        give it in `families`.

- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  also returns the combined effect expected under each null model
  (`component = "expected"`), on the scale of the single and combined
  effects, with its interval. The interval comes from the same
  simulation draws (or, with the delta method, the same gradient) as the
  other estimates, so it accounts for the covariance of the means it
  uses; the expected effect is not tested (`p_value` is `NA`). It is not
  given for the dominance model, which reports the interaction only.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it with
  its interval in `type = "effects"` and `"time"`
  ([\#1](https://github.com/pabloamadorc/must/issues/1)); in
  `type = "time"` the series are drawn slightly apart at each time so
  that their intervals do not overlap.

## must 0.3.0

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  `must_interactions` objects has been redesigned and draws four kinds
  of figure, chosen with `type`:

  - `"effects"` (the new default): for each interaction, the effect of
    each stressor alone, the combined effect expected under the null
    model, the combined effect observed and the interaction, with its
    class at the right: how the interaction arises.
  - `"interactions"`: the interactions alone, one row each, on the scale
    of the null model or as relative deviations (`scale`), optionally
    under headers by set, time or group (`group_by`).
  - `"models"`: the interaction under each null model as a deviation
    relative to the reference, with its class: whether the conclusion
    depends on the null model.
  - `"time"`: one figure per set with the single and combined effects
    and the interaction over the sampling times.

  Sets, times and groups are chosen with `set_id`, `time` and `context`;
  labels with `labels`, `stressor_labels`, `label_style` and
  `label_width`. Classes are written as codes (`S+`, `S-`, `A+`, `A-`,
  `n.d.`) or names (`classes`). Long figures are split into pages
  (`per_page`). Infinite estimates, estimates outside given limits and
  intervals cut by the limits end in arrows (`type = "models"` cuts
  intervals that reach far beyond the estimates).
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns the
  rows drawn invisibly, and arguments it does not use are now an error
  instead of being passed to
  [`plot.default()`](https://rdrr.io/r/graphics/plot.default.html).

- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  no longer fails with glmmTMB 1.1.11 to 1.1.15 when two or more
  treatment combinations have only zeros (or only successes):
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) of those versions fails
  for a model with two or more parameters fixed at the boundary, and the
  covariance of the fixed effects is now built from that of the
  estimated parameters.

- Andreu Rico is now an author and copyright holder of the package:
  `citation("must")` and the methods written by
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md)
  cite both authors. The README and `DESCRIPTION` name the projects that
  fund must.

## must 0.2.0

- The package has a website, <https://pabloamadorc.github.io/must/>,
  with the help pages, the vignettes and the case studies.

- Data: `polazzo_zooplankton` now has every taxon of the source (its
  eight columns are unchanged), and two new tables hold the other
  communities of that experiment (`polazzo_phytoplankton`,
  `polazzo_macroinvertebrates`). New data of Hermann et al. (2024), an
  outdoor mesocosm experiment with an insecticide (imidacloprid) and
  three temperature regimes (ambient, elevated and heatwaves):
  zooplankton, phytoplankton, macroinvertebrates, water quality,
  nutrients, leaf litter decomposition and imidacloprid concentrations
  (`hermann_zooplankton` and six more tables). Community tables have one
  column per taxon, with its name in the source file in the attribute
  `"taxa"`.

- New data of six experiments with different designs, from two to five
  stressors: drought and plant invasion on field plots in blocks
  (`alba_arthropods`), salinisation and nutrient enrichment in two
  orders (`fuggle_biofilms`), temperature, photoperiod and microbiome
  removal in two diatoms (`giesler_diatoms`), temperature, salinity and
  oxygen in horseshoe crab embryos (`vasquez_embryos`), four stressors
  on stream mesocosms fed by header tanks (`hunn_invertebrates`) and
  five global changes on split plots (`niboyet_denitrification`). The
  article “Case studies” of the package website reanalyses each of them.

- New vignette, “Two mesocosm experiments”
  ([`vignette("mesocosms")`](https://pabloamadorc.github.io/must/articles/mesocosms.md)):
  the whole workflow, from the design to the methods paragraph, on the
  phytoplankton and macroinvertebrates of Polazzo & Rico (2021) and the
  zooplankton, chironomids and leaf litter decomposition of Hermann et
  al. (2024), with baselines common to all stressors or per stressor, a
  density declared continuous, a taxon eliminated by a stressor, the
  null models suggested for each response and a test of equivalence.

- New
  [`report_interactions()`](https://pabloamadorc.github.io/must/reference/report_interactions.md):
  writes the methods of an analysis from the settings of the output of
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  and, if given, of
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  and
  [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md):
  the design, the model of each response and how its error distribution
  was chosen, the null models and why (the criteria of
  [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md)
  or a `justification`), how the interactions were estimated and tested,
  and how they were classified, with the works cited. A table lists
  every decision with the function and argument that control it, the
  value used, its default and its source (default, set by the user,
  chosen by must, estimated, suggested or recorded).
  [`format()`](https://rdrr.io/r/base/format.html) gives plain text or
  markdown for R Markdown and Quarto documents. To support it,
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  and
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  record the versions of must, R and the packages used and whether the
  seed was given,
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  keeps a summary of the models in `settings$fit`, and the outputs of
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  and
  [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md)
  keep `alpha` (and the null models compared) as attributes.

- New logo: the red hexagon with the name of the package, on a white
  background.

- New
  [`suggest_null_models()`](https://pabloamadorc.github.io/must/reference/suggest_null_models.md):
  the guidelines of Schäfer & Piggott (2018, Fig. 3) for the choice of a
  null model, from whether the stressors act similarly, whether one acts
  specifically on physiology, whether the effect is mortality, whether
  the stressor-effect relationship or the distribution of sensitivities
  is known, how the sensitivities are correlated and how large the
  effects of the stressors alone are relative to the effect limit.
  Unknown criteria take every value, and all the null models they lead
  to are kept, with the steps that lead to each, why the others are
  excluded and which unknown criteria would change the choice. The
  effects can be given or estimated from a fitted model (also one fitted
  outside must) in every contrast set and time, from the cells with one
  stressor alone, with intervals: a criterion whose interval spans its
  threshold stays unknown. Stressors may increase the response: each
  effect has a direction and each set the interaction type of Piggott et
  al. (2015); concentration addition needs effects in the same direction
  and the stress addition model no increase; and for a proportion that
  the stressors increase, the guidelines are applied to its complement,
  on which the interactions are then estimated.
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  takes the result as `null_models`, checks its `sensitivity` and keeps
  its criteria and reasons in `settings$null_model_choice`.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  gains `shared`, for rows that belong to every group of a `by` column:
  a control common to two exposure regimes, to two orders of application
  of the stressors, or to upstream and downstream ponds. Those rows
  enter the analysis once and supply the cells that each group lacks,
  instead of being copied into every group.
  [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  and
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  (also for models fitted outside must) use them in the sets of each
  group; `set_cells` gives the group in which each cell was observed.

- `baseline` in
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  can be a named list with the times before each stressor was applied,
  for stressors that started later than others (drying started after the
  warming and shading treatments): an interaction is not estimated
  before all of its stressors were applied, and the interactions among
  the other stressors are. With `time_structure = "additive"`, those
  samplings are coded with the stressors not yet applied at their
  control.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  lists as missing, within each `by` group, only the combinations of the
  levels used in that group, and checks the labels of the treatments:
  levels that differ only in letter case or spaces (“control” and
  “Control”) and labels that are not valid UTF-8 text (a file read with
  the wrong encoding) give a warning, and levels of a stressor observed
  in only some `by` groups, which may be one treatment under two labels,
  are pointed out.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  has been checked on 36 published experiments with very different
  designs, which motivated the changes above.

- Equivalence:
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  gains `margin` (no default), the largest negligible deviation as a
  share of the response of the reference cell. Every interaction now has
  its relative deviation, (observed − expected) / reference, the same
  quantity for every null model (`relative`, `relative_lower`,
  `relative_upper`); with a margin it is also tested for equivalence
  with two one-sided tests (`p_equivalence`, `p_equivalence_adjusted`),
  each from the distance to the margin on a scale on which the variance
  of a mean does not depend on the mean (the same with both `inference`
  methods).
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  (`verdict`) and [`summary()`](https://rdrr.io/r/base/summary.html)
  combine both tests into four verdicts: deviation, negligible
  deviation, equivalent and inconclusive, so that “additive” can be a
  claim rather than a failure to detect a deviation.

- [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  no longer chooses between the Poisson and the negative binomial by AIC
  for counts with its default candidates: it fits the negative binomial
  and uses the Poisson only if that does not converge, as happens when
  the counts show no overdispersion (`reason` says so). With
  overdispersed counts and four units per combination, the AIC chose the
  Poisson in a fifth of simulated experiments, and the residual checks
  did not exclude it, so the tests rejected true null models too often
  (7% at a nominal 5%); with the new rule they stayed at 5–6%.
  Candidates given in `families` are still chosen by AIC.

- For a [`glm()`](https://rdrr.io/r/stats/glm.html) whose dispersion is
  estimated (quasi-Poisson, quasi-binomial and the other families except
  Poisson and binomial),
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  now uses a t distribution with its residual degrees of freedom, as
  [`summary.glm()`](https://rdrr.io/r/stats/summary.glm.html) does;
  emmeans gives such models infinite degrees of freedom, which made
  their tests reject a true null model too often with few units. Results
  for these models change.

- New
  [`compare_null_models()`](https://pabloamadorc.github.io/must/reference/compare_null_models.md):
  for each interaction estimated under two or more null models, whether
  all of them flag a deviation with the same sign (`"robust"`), only
  some (`"model_dependent"`), none (`"none"`) or some in opposite
  directions (`"conflicting"`), with what each null model flags.
  [`summary()`](https://rdrr.io/r/base/summary.html) counts these cases
  when there are two or more null models.

- The default of `null_models` in
  [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  is now `"AD"` (it was `c("AD", "MU", "DO")`): in simulated experiments
  generated without interaction by five mechanisms (AD, MU or BL, DO,
  SAM and CA), AD flagged the fewest false interactions on average among
  the null models that two-level factorials can test, under a rule fixed
  before the simulations (see “Default null model” in
  [`?estimate_interactions`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  and
  [`vignette("must")`](https://pabloamadorc.github.io/must/articles/must.md)).
  `null_models = c("AD", "MU", "DO")` gives the previous results. The
  simulation script, the rates of every scenario and the report are
  installed in `system.file("simulations", package = "must")`.

- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  gains the Bliss independence null model (`null_models = "BL"`; Bliss
  1939): single and combined effects relative to the reference cell, the
  net interaction wK - prod(wi) and, for three stressors, the emergent
  interaction of Beppler et al. (2016), with its rescaled value
  (`rescaled`) and the descriptive class of Beppler et al.
  (`rescaled_class`). As for the other null models, a deviation is
  judged from the interval and the p-value; the cut-offs only describe
  its size. The emergent interaction is `not_defined` for four or more
  stressors.

- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  is now generic and also analyses models fitted outside must
  ([`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html),
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html),
  [`glmmTMB::glmmTMB()`](https://rdrr.io/pkg/glmmTMB/man/glmmTMB.html)
  and the other models supported by emmeans), given the output of
  [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  for their data. The means of the treatment combinations are those of
  emmeans, the degrees of freedom those that emmeans gives or those set
  in the new `df` argument, and `diagnostics$means` lists the means
  used. Quantities that the model fixes at zero are `not_applicable`,
  and means that the model cannot estimate or that lie at the boundary
  of its link make their contrasts `not_estimable`. emmeans is a
  suggested package.

- Two more null models from ecotoxicology: the stress addition model
  (`null_models = "SAM"`; Liess et al. 2016), whose beta distribution of
  stress capacity is set with `sam_shape`, and concentration addition
  (`"CA"`, Loewe additivity), which fits a log-logistic dose-response
  curve to the doses of each stressor tested alone and needs at least
  two of them. Both give the net interaction on the scale relative to
  the reference cell.

- [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  also classifies the BL, SAM and CA interactions.

## must 0.1.0

First public release.

- [`describe_design()`](https://pabloamadorc.github.io/must/reference/describe_design.md)
  reports, before any model is fitted, the observed and missing
  treatment combinations, the contrast sets the design identifies (net
  deviation and, for three or more stressors, the pure highest-order
  interaction), cells shared by several sets, the replication unit,
  subsamples, repeated measures and unbalanced sampling. With `groups`
  it reports the stressors applied to whole groups of units (blocks,
  whole plots, rooms) and flags the contrast sets confounded with
  differences among groups. `baseline` declares pre-treatment sampling
  times, and `background = "all"` adds contrast sets with the other
  stressors at their non-control levels.
- [`fit_responses()`](https://pabloamadorc.github.io/must/reference/fit_responses.md)
  fits a cell-means GLMM with glmmTMB to one or several responses and
  selects the error distribution by convergence, DHARMa residual checks
  and AIC. It handles numbers of successes out of a number of trials
  (`trials`), counts per unit of sampling effort (`offset`), one
  dispersion per `by` group or per treatment combination (`dispersion`)
  and treatment combinations with only zeros (or only successes), whose
  means are fixed at the boundary of the link. Random intercepts for
  repeated units and estimable groups are added automatically, and
  removed when their variance is estimated at zero.
- [`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
  computes single, combined and interaction effects under the simple
  addition (AD), multiplicative (MU) and dominance (DO) null models,
  with Krinsky–Robb simulation or the delta method and adjusted
  p-values. By default it corrects for small samples (REML covariance
  and t distributions with the degrees of freedom of the experimental
  units); `correction = "none"` gives the asymptotic procedure of Madge
  Pimentel et al. (2025). Contrasts that involve a combination with only
  zeros are tested from the probability of that outcome under the null
  model, and designs with several sampling times also get the average of
  each effect over the times.
- [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
  applies the directional classification of Piggott et al. (2015) under
  AD and MU, extended to sets of three or more stressors.
- [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  `must_interactions` objects, the example data set
  `polazzo_zooplankton` and `citation("must")`.
