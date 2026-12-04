# Colours and theme of the gcTMB plots

The plots of gcTMB
([`plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md),
[`viewcurves`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
and the plot of
[`profile.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md))
share a palette and a theme, which these functions make available for
other graphs. Groups (factors) are coloured by the discrete palette
*Bloom*: lake, berry, amber, moss, iris, rose, clay, sky, ash and navy,
in that order; more than ten groups get colours interpolated between
these. Numeric covariates are coloured by the gradient *Ember*, from
sand through rust and wine to aubergine. A single curve is drawn in
lake. The theme is
[`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html) with
light beige facet strips.

## Usage

``` r
gcTMBpalette(n, type = c("discrete", "numeric"))

scale_colour_gcTMB(..., discrete = TRUE)

scale_color_gcTMB(..., discrete = TRUE)

scale_fill_gcTMB(..., discrete = TRUE)

theme_gcTMB(base_size = 11)
```

## Arguments

- n:

  Integer. The number of colours.

- type:

  Character string. "discrete" (default) for the colours of groups,
  "numeric" for the gradient of numeric covariates.

- ...:

  Further arguments of
  [`discrete_scale`](https://ggplot2.tidyverse.org/reference/discrete_scale.html)
  (e.g. `name`, `drop`) or
  [`scale_colour_gradientn`](https://ggplot2.tidyverse.org/reference/scale_gradient.html)
  (e.g. `name`, `limits`).

- discrete:

  Logical. TRUE (default) for groups (factors), FALSE for a numeric
  variable.

- base_size:

  Numeric. The base font size of the theme.

## Value

`gcTMBpalette`: a character vector of colours. `scale_colour_gcTMB`,
`scale_fill_gcTMB`: a ggplot2 scale. `theme_gcTMB`: a ggplot2 theme.

## Details

Other colours can be set for all gcTMB plots with the options
`gcTMB.palette` (a vector of colours for the groups, used in order) and
`gcTMB.palette.numeric` (a vector of colours that the gradient runs
through, from the lowest value to the highest), e.g.
`options(gcTMB.palette = c("#1B9E77", "#D95F02", "#7570B3"))`; `NULL`
restores the defaults. As the graphs are ggplot2 graphs, the colours of
a single graph can also be changed by adding a scale, e.g.
`p + ggplot2::scale_colour_manual(values = cols)` (with the same
`scale_fill_manual` for the confidence bands).

## Examples

``` r
gcTMBpalette(4)
#> [1] "#1F78B4" "#A3304D" "#F29E1F" "#4C9A5B"
gcTMBpalette(5, type="numeric")
#> [1] "#EBCB8B" "#D98C4A" "#B5523B" "#7E2F45" "#3F1E3A"
library(ggplot2)
ggplot(FabaHeights26, aes(DAS, Height, colour=Genotype)) +
  geom_point(alpha=0.4) +
  scale_colour_gcTMB() +
  facet_wrap(~ Soil) +
  theme_gcTMB()
```
