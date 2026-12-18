# Few replicates: the small-sample correction

Multiple-stressor experiments rarely have many replicates. Behind the
545 freshwater stressor interactions examined by Burgess et al. (2022),
fewer than 1% of the experiments had more than eight replicates per
treatment, and the authors estimate that detecting interactions of the
size most often reported at least half of the time would need more than
18. With three to five units per treatment combination, the way the
uncertainty of an interaction is computed decides how often a true null
model is rejected. This article compares the two settings of
`correction` in
[`estimate_interactions()`](https://pabloamadorc.github.io/must/reference/estimate_interactions.md)
on simulated experiments, where the truth is known, and explains why
must uses the small-sample correction by default.

## Two ways to compute the uncertainty

Both settings compute the interaction from the means of the fitted model
(the post-estimation inference of Madge Pimentel et al. 2025) and obtain
its uncertainty by simulating the fixed effects of the model (Krinsky &
Robb 1986). They differ in the distribution of the draws:

- `correction = "none"`: a normal distribution with the covariance of
  the maximum-likelihood fit, as in Madge Pimentel et al. (2025). This
  is an asymptotic approximation, accurate when the experiment has many
  units: their factorial case study had 64 mesocosms, and their
  simulations of it rejected the true null model in 5.1–5.9% of the data
  sets.
- `correction = "small_sample"`, the default: the covariance of the REML
  refit of the model, and draws from a multivariate t whose degrees of
  freedom are those of the experimental units (in a 2 x 2 factorial, the
  observations minus the four treatment means). For a Gaussian response
  tested against simple addition, its intervals are those of the t test
  of [`lm()`](https://rdrr.io/r/stats/lm.html): exactly with
  `inference = "delta"`, approximately with the draws.

With few units the asymptotic draws are too narrow for two reasons.
Maximum likelihood divides the residual sum of squares by the number of
observations instead of the residual degrees of freedom, and the normal
distribution ignores that the variance is itself an estimate. For a
Gaussian 2 x 2 factorial, the width of the asymptotic interval as a
fraction of the exact one is:

``` r

units <- c(3, 4, 6, 10)
df <- 4 * units - 4
round(setNames(sqrt(df / (4 * units)) * qnorm(0.975) / qt(0.975, df), units), 2)
#>    3    4    6   10 
#> 0.69 0.78 0.86 0.92
```

With three units per combination the asymptotic interval is only 0.69
times as wide as it should be, and a test that rejects when the interval
excludes zero rejects too often.

## The simulation

`small_sample_correction.R`, installed with must, simulates 2 x 2
factorials with 3, 4, 6 or 10 units per treatment combination and four
kinds of response: Gaussian (mean 50 in the control, standard deviation
10), positive continuous (gamma, coefficient of variation 30%), counts
(negative binomial, mean 50 in the control, size 5) and sparse counts
(negative binomial, mean 5, size 2). The stressors alone lower the
response to 0.6 and 0.7 of the control, and the combination follows the
null model tested, simple addition (AD) or multiplication (MU), or lies
15% or 30% of the control above its expectation (an antagonism). Each
scenario has 400 experiments per deviation, analysed twice with the same
seed, once with each correction: both methods analyse the same
experiments, with the distribution that generated the data, so they
differ only in the inference. With sparse counts the model could not be
fitted in up to 10% of the experiments (with three units per
combination); those experiments are left out of both methods alike. The
rates of every scenario are installed with the script:

``` r

results <- read.csv(system.file("simulations", "small_sample_correction.csv",
                                package = "must"))
```

To repeat it, or to run it with the design of a planned experiment after
editing a copy (about a quarter of an hour on two cores with 100
experiments per scenario):

``` r

REPLICATES <- 100
CORES <- 2
source(system.file("simulations", "small_sample_correction.R", package = "must"))
```

## Type I error

![Share of the experiments without interaction in which the null model
that generated them was rejected at the 5% level (dashed line). Bars:
two Monte Carlo standard errors on each
side.](small-sample_files/figure-html/type-one-1.png)

Share of the experiments without interaction in which the null model
that generated them was rejected at the 5% level (dashed line). Bars:
two Monte Carlo standard errors on each side.

With the correction, the tests rejected a true null model in 1–7% of the
experiments, close to their 5% level at every size; the lowest rates,
with sparse counts and three or four units, make those tests
conservative. Without it, they rejected it in 9–17% of the experiments
with three units per combination (2.6 times the declared rate on
average), 7–15% with four and still 5–10% with ten. The 95% intervals
behaved accordingly: with three units, those of the asymptotic draws
contained the true interaction in 83–91% of the experiments, and those
with the correction, 43–89% wider, in 93–99%.

## Power

![Share of the experiments in which an interaction of 30% of the control
was detected.](small-sample_files/figure-html/power-1.png)

Share of the experiments in which an interaction of 30% of the control
was detected.

Without the correction, the tests detected more true interactions. With
three units and an interaction of 30% of the control, they detected it
in 13–54% of the experiments, against 4–29% with the correction. Both
are low: with the replication of most experiments, even an interaction
of 30% of the control is missed more often than not, and with counts it
is rarely detected at all.

The extra detections are not extra power. A test that rejects more true
null models also detects more true interactions, as any test does when
its level is raised. To compare the methods on equal terms, the
threshold of the p-value of each was set, in each scenario, so that it
rejects no more than 5% of the experiments without interaction:

![Power against an interaction of 30% of the control when the p-value
threshold of each method rejects no more than 5% of the experiments
without interaction of the same
scenario.](small-sample_files/figure-html/equal-error-1.png)

Power against an interaction of 30% of the control when the p-value
threshold of each method rejects no more than 5% of the experiments
without interaction of the same scenario.

At equal type I error the two methods detect the same interactions. Over
the 64 scenarios with an interaction, the power of the corrected tests
differed from that of the asymptotic ones by 0.1 points on average (from
-3 to 4), within the Monte Carlo error: the correction changes the
threshold, hardly the ranking of the experiments. To reject only 5% of
the experiments without interaction, the asymptotic tests needed, with
three units, a p-value below a threshold between 0.0005 and 0.025,
depending on the scenario. A test at a nominal 5% without the correction
is in fact a test at about 13% with three units per combination, and the
detections it adds are those that a test at that level would add.

## When most detections are false

Whether a detected interaction is real depends on both rates. If half of
the interactions tested in a set of experiments were zero and half were
30% of the control, the share of the detected interactions that are
false would be:

    #>   units small_sample none
    #> 1     3           26   31
    #> 2     4           22   29
    #> 3     6           19   23
    #> 4    10           14   16

averaged over responses and null models, in %. Low power makes many
detections false whatever the method; a type I error above its nominal
level adds false ones without the reader knowing.

## Resolution and exaggeration

Both methods share a limit that no inference removes. The resolution of
an experiment, the half-width of the interval of an interaction (here
the median over the experiments without interaction, as a share of the
control mean), is about the smallest interaction that it detects in half
of the experiments:

    #>   units small_sample  none
    #> 1     3       47–102 29–61
    #> 2     4        36–76 26–56
    #> 3     6        27–56 23–47
    #> 4    10        19–43 17–39

in % of the control mean, over the Gaussian, gamma and negative binomial
responses with a control mean of 50 and both null models (sparse counts
need much larger interactions). The intervals of the correction are
wider because they are honest about the uncertainty, not because they
lose information: at equal type I error both methods detected the same
interactions.

When the true interaction is smaller than the resolution, the
interactions that are detected are those that happened to come out
large. Among the interactions detected, the mean ratio of the absolute
estimate to the true interaction was:

    #>   units small_sample_15 none_15 small_sample_30 none_30
    #> 1     3             5.3     4.4             3.0     2.5
    #> 2     4             4.8     4.2             2.5     2.3
    #> 3     6             3.9     3.6             2.1     2.0
    #> 4    10             3.0     2.9             1.8     1.7

averaged over the four responses and both null models, for interactions
of 15% and 30% of the control. With three units and the correction, a
detected interaction of 15% of the control was on average 5.3 times too
large, and 12% of those detections had the wrong sign: the type M and
type S errors of Gelman & Carlin (2014), which Burgess et al. (2022)
described for multiple-stressor experiments. The asymptotic tests
exaggerate somewhat less only because they reject at a lower threshold,
which is also why they reject true null models more often. Reporting
every interaction by its magnitude, with its interval and the resolution
of the experiment, keeps these errors in view
([`vignette("reporting")`](https://pabloamadorc.github.io/must/articles/reporting.md)).

## When power is low

The small-sample correction does not make an experiment less powerful;
it makes its tests mean what they say. When few replicates are possible,
power is a matter of design and reporting, not of the inference:

- More replicates, rather than more treatment levels:
  [`simulate_design()`](https://pabloamadorc.github.io/must/reference/simulate_design.md)
  gives the power and the resolution of a planned design under the same
  workflow, and
  [`plan_units()`](https://pabloamadorc.github.io/must/reference/plan_units.md)
  compares numbers of units
  ([`vignette("reporting")`](https://pabloamadorc.github.io/must/articles/reporting.md)).
- A level chosen in advance. If missing an interaction costs more than
  reporting a false one, test at 10% with the correction (`alpha = 0.1`
  in
  [`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)).
  With three units such tests rejected a true null model in 5–11% of the
  experiments and detected an interaction of 30% of the control in
  7–45%; the asymptotic tests at a nominal 5% rejected it in 9–17% and
  detected it in 13–54%, while reporting 5%. With six units or more, the
  corrected tests at 10% detected at least as many interactions as the
  asymptotic ones at 5%.
- Magnitudes rather than verdicts: the estimate, its interval, the
  relative deviation and the resolution show how large an interaction
  can be,
  [`design_analysis()`](https://pabloamadorc.github.io/must/reference/design_analysis.md)
  how much a detection from this design would exaggerate it, and an
  equivalence margin (`margin`) tells a negligible interaction from an
  undetected one.
- Several experiments analysed together, or a meta-analysis of their
  estimates, when one experiment cannot have the replication needed.

## The default

must keeps `correction = "small_sample"` as the default: with the
replication of most multiple-stressor experiments it is the setting
whose 5% means 5%, and at equal type I error it loses no power. `"none"`
remains for comparison with published analyses and for experiments with
many units, where the two settings agree. The comparison covers models
with the distribution that generated the data; `workflow_calibration.R`,
also installed with must, checks the whole workflow, including the
choice of the distribution
([`vignette("must")`](https://pabloamadorc.github.io/must/articles/must.md),
“Few replicates: the small-sample correction”).

## References

Burgess, B. J., Jackson, M. C., & Murrell, D. J. (2022). Are experiment
sample sizes adequate to detect biologically important interactions
between multiple stressors? *Ecology and Evolution*, 12(9), e9289.
<https://doi.org/10.1002/ece3.9289>

Gelman, A., & Carlin, J. (2014). Beyond power calculations: Assessing
type S (sign) and type M (magnitude) errors. *Perspectives on
Psychological Science*, 9(6), 641–651.
<https://doi.org/10.1177/1745691614551642>

Krinsky, I., & Robb, A. L. (1986). On approximating the statistical
properties of elasticities. *The Review of Economics and Statistics*,
68(4), 715–719. <https://doi.org/10.2307/1924536>

Madge Pimentel, I., Albini, D., Beermann, A. J., Leese, F., Macaulay, S.
J., Matthaei, C. D., Orr, J. A., Piggott, J. J., & Schäfer, R. B.
(2025). Hypothesis-driven research on multiple stressors: An analytical
framework for stressor interactions. *Ecology and Evolution*, 15,
e71959. <https://doi.org/10.1002/ece3.71959>
