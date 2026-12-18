# Colours of the plots of must

The colours that the plots of must use, as a vector, to use them in
other figures: six tones in three versions (categorical, darker for
lines and points on white, and diverging around white) and a ramp
between them.

## Usage

``` r
must_palette(type = "categorical", n = NULL, palette = NULL)
```

## Arguments

- type:

  `"categorical"` (default; six tones for groups), `"metric"` (the same
  tones, with the light ones darkened so that lines and points show on
  white), `"diverging"` (from negative values, red, to positive ones,
  blue, through white at zero) or `"sequential"` (from low values, red,
  to high ones, blue).

- n:

  Number of colours. Default: the tones of the palette (six, seven for
  `"diverging"`); for `"diverging"` and `"sequential"`, any number,
  interpolated between them.

- palette:

  `NULL` (default) for the palette in the option `must.palette`
  (`"must"` unless set otherwise), `"must"` for the palette of the
  package, the name of a palette of
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)
  (such as `"viridis"`, `"cividis"`, `"inferno"` or `"Blue-Red 3"`; see
  [`grDevices::hcl.pals()`](https://rdrr.io/r/grDevices/palettes.html)),
  a vector of colours or a function that returns `n` colours. The plots
  of must take the same values in their argument `palette`.

## Value

A character vector of colours (named by tone for the palette of the
package, without `n`).

## Details

The palette of the package has six tones: blue (`#1565C0`), teal
(`#2CA6A4`), mint (`#7BC8B6`, darkened to `#4FA58F` in the metric
version), sand (`wheat`, `#F5DEB3`; `#9C6B12` in the metric version and
`wheat2`, `#EED8AE`, in the diverging one), orange (`#E67E22`) and brick
red (`firebrick`, `#B22222`). The sequential ramp goes from brick red to
blue through the metric tones; the diverging one from brick red
(negative) to blue (positive) through white. The dark mint of the metric
version is hard to tell from teal, so where both could be groups of one
plot the plots use violet (`#6A51A3`), of the same family, instead.

In the plots, the null models keep their colour (simple addition blue,
multiplicative teal, Bliss independence violet, `#6A51A3`, dominance
sand, stress addition orange, concentration addition brick red), the
effects of the stressors alone are blue and the interactions orange
(over time, each stressor alone keeps its colour: blue, teal, sand,
violet and brick red, in the order of the stressors), the classes of
[`classify_interactions()`](https://pabloamadorc.github.io/must/reference/classify_interactions.md)
go from brick red (negative synergism) to blue (positive synergism),
interactions over a surface follow the diverging ramp and power the
sequential one. Reference lines are brick red and missing values light
grey (`grey92`).

To use another palette in every plot of a session, set the option:
`options(must.palette = "viridis")`. Another palette replaces all the
tones: the null models and classes take colours from it in order, and
the ramps run through it. With a vector of colours (or a function), the
stressors alone take its first five colours and the interaction the
sixth, or, with fewer colours, the stressors take all but the last and
the interaction the last, so that the interaction never shares the
colour of a stressor alone. A vector that starts with black, such as
`grDevices::palette.colors(palette = "Okabe-Ito")`, gives the first
stressor the colour of the observed combination: leave black out.

## See also

[`theme_must()`](https://pabloamadorc.github.io/must/reference/theme_must.md)
for the theme of the ggplot2 versions of the plots.

## Examples

``` r
must_palette()
#>      Blue      Teal      Mint      Sand    Orange     Brick 
#> "#1565C0" "#2CA6A4" "#7BC8B6" "#F5DEB3" "#E67E22" "#B22222" 
must_palette("diverging", n = 11)
#>  [1] "#B22222" "#D15922" "#E7903E" "#ECC692" "#F4E7CE" "#FFFFFF" "#AFDDD3"
#>  [8] "#6BC1B2" "#3BACA7" "#228BAF" "#1565C0"
must_palette("sequential", n = 5, palette = "viridis")
#> [1] "#4B0055" "#00588B" "#009B95" "#53CC67" "#FDE333"
graphics::barplot(rep(1, 6), col = must_palette("metric"), border = NA)
```
