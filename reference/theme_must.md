# A ggplot2 theme for the plots of must

The theme of the ggplot2 versions of the plots of must (the methods of
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)):
[`ggplot2::theme_classic()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
with the panel boxed by the axes on its four sides (ticks without labels
at the top and right), strips in light grey with a black border and bold
text outside the axes, and the legend at the bottom. Add it to any
ggplot to match the figures of must.

## Usage

``` r
theme_must(base_size = 10, base_family = "", box = TRUE)
```

## Arguments

- base_size:

  Base font size, in points. Default 10.

- base_family:

  Base font family. Default `""` (the device's).

- box:

  `TRUE` (default) to draw the axes on the four sides of the panel. It
  adds secondary axes to the plot (`guides(x.sec, y.sec)`), so leave it
  `FALSE` for plots with secondary axes of their own.

## Value

A list of ggplot2 components (the theme and, with `box = TRUE`, the
guides of the secondary axes), to add to a plot with `+`.

## See also

[`must_palette()`](https://pabloamadorc.github.io/must/reference/must_palette.md)
for the colours.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point() +
  scale_colour_manual(values = unname(must_palette("metric", n = 3))) +
  theme_must()
```
