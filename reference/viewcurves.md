# Viewer of observed growth curves

A Shiny app to step through the individuals of a data set and see the
observed curve of each, with the other individuals in the background,
filters by covariates, colour and line type by covariates, and below it
the growth rate between successive observations (`output="html"`); or
two ggplot2 graphs of all the individuals, of the curves and of their
growth rates, with the curves of the largest increase and decrease
between successive observations in red (`output="jpeg"`).

## Usage

``` r
viewcurves(
  data,
  x,
  y,
  id = NULL,
  covariates = NULL,
  colour = NULL,
  linetype = NULL,
  rows = NULL,
  cols = NULL,
  means = FALSE,
  output = c("html", "jpeg"),
  outliers = 1,
  file = NULL,
  ...
)
```

## Arguments

- data:

  A data frame.

- x:

  The column of the times (the x axis), unquoted.

- y:

  The column of the response (the y axis), unquoted.

- id:

  Columns, unquoted, with [`c()`](https://rdrr.io/r/base/c.html) for
  several, or NULL. The columns that together identify an individual;
  NULL (default) for a single curve of all observations. In the app, the
  individuals can also be stepped through by the values of one of
  several columns, e.g. by plot, see Details.

- covariates:

  Columns, unquoted, with [`c()`](https://rdrr.io/r/base/c.html) for
  several, or NULL. Columns for the filters and the colour and line type
  of the curves.

- colour, linetype:

  A column, unquoted, or NULL. The covariate that sets the colour or the
  line type; NULL (default) for none when the app starts (both can be
  changed in the app), and for the first two covariates with
  `output="jpeg"`.

- rows, cols:

  A column, unquoted, or NULL (default). With `output="jpeg"`, the
  covariate whose values split the graphs into rows or columns of
  panels: a character, factor or logical column, or a numeric one with
  at most 12 distinct values. It need not be among `covariates`.

- means:

  Logical or "only". With `output="jpeg"`, TRUE draws the mean curves of
  the groups over the individual curves, "only" the mean curves alone;
  FALSE (default) none.

- output:

  Character string. "html" (default) for the Shiny app; "jpeg" for the
  two graphs of all the individuals.

- outliers:

  Non-negative integer. With `output="jpeg"`, the number of individuals
  drawn in red for each direction, the largest increase and the largest
  decrease between successive observations, so up to twice as many
  individuals in all; 0 for none. Default 1. The same argument of
  [`plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)
  counts the observations with the largest absolute residuals.

- file:

  Character string or NULL. With `output="jpeg"`, the JPEG file to write
  the two graphs to (12 inches wide, 5 inches high plus 2.5 for each row
  of panels after the first, at 150 dpi); NULL (default) draws them.

- ...:

  Only for misspelled argument names: a name within one or two letters
  of exactly one argument is read as that argument, with a message, e.g.
  `covariate` as `covariates`, and the British or American spelling of
  an argument (e.g. `color` for `colour`) without one; any other
  argument is an error, as for a function without `...`. The methods of
  gcTMB read misspelled arguments in the same way.

## Value

With `output="html"`, a `shiny.appobj`. With `output="jpeg"`, invisibly,
a list of the two ggplot graphs, `curves` and `rate`, and `outliers`, a
data frame of the individuals drawn in red: `id`, `direction`
("increase" or "decrease"), `rate` (the growth rate) and `from` and `to`
(the interval of `x`); with `means="only"`, none.

## Details

The columns are given unquoted, as the aesthetics of
[`aes()`](https://ggplot2.tidyverse.org/reference/aes.html) in ggplot2,
e.g. `x=DAS`, and several with [`c()`](https://rdrr.io/r/base/c.html),
e.g. `id=c(Plot, Plant)`; a name with spaces in backticks, e.g.
`` x=`Days after sowing` ``. A character string, e.g. `x="DAS"`, gives
an error.

The individuals are the combinations of the `id` columns, e.g.
`id=c(Plot, Plant)` for plants numbered within plots, and are labelled
by their values joined by ":". Without `id`, all observations are one
curve. The rows are sorted by `x` within each individual, and rows with
a missing `x` or `y` are left out.

With several `id` columns, the app can also step through the values of
each column that has fewer values than there are individuals, e.g. the
plots of `id=c(Plot_ID, Plant_ID)`: "Step through" chooses the level,
from the individuals (the default) to the coarsest column, and the
selected unit shows all its individuals together, each still a curve of
its own, in both graphs. The order of the `id` columns does not matter
for this. Changing the level keeps the place: a plant moves to its plot,
and a plot to its first plant.

Each covariate gets a filter: a choice of one value for a character,
factor or logical covariate, or a numeric one with at most 12 distinct
values, and a range for the other numeric covariates. The filters select
observations, and the previous and next buttons (or the left and right
arrow keys) step through the individuals with observations left. The
covariates can also set the colour of the curves (a continuous scale for
numeric covariates with more than 12 values) or their line type
(covariates with at most 6 values). The covariates of the selected
individual, from its first observation, are shown below the title of the
graph. With "Same axes for all individuals" (on by default), both graphs
keep their axes as the individuals change: the graph of the curves the
range of `x` and `y` of all observations, and the graph of the growth
rate the range of the growth rates of all individuals. Moving the mouse
over a graph shows the observation nearest to it: its individual, `x`
and `y` (the selected individual first, then the others shown), or on
the graph of the growth rate the interval and the rate.

The growth rate is the difference of `y` between successive observations
divided by the difference of `x`, drawn at the middle of each interval;
observations at the same `x` give no rate.

The app needs the package shiny. It is returned as a `shiny.appobj`,
which starts when it is printed, e.g. by calling `viewcurves()` at the
console, or with
[`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html).

With `output="jpeg"`, the two graphs are drawn side by side, or written
to the JPEG file `file`. Without `colour` and `linetype`, the first two
covariates set them: the one with more distinct values the colour, the
other the line type (if it has at most 6 values; the first of them on a
tie). A single covariate sets the colour. The `outliers` individuals
with the largest positive growth rate (the steepest increase between two
successive observations) and the `outliers` individuals with the most
negative growth rate (the steepest decrease), each individual counted at
its own steepest interval, are drawn in red in the graph of the curves
and labelled at their last observation, the others fainter; they are
reported by a message and returned. A single wrong measurement shows up
as an increase followed by a decrease, or the reverse.

With `output="jpeg"`, `rows` and `cols` split both graphs into panels by
a covariate, as
[`facet_grid()`](https://ggplot2.tidyverse.org/reference/facet_grid.html)
of ggplot2, e.g. `rows=Treatment, cols=Soil`; each individual goes to
the panel of its first observation. `means=TRUE` draws, in each panel,
the mean curve of each group of the colour (and line type) covariate as
a thick line with points, over the individual curves drawn fainter, and
the mean growth rate likewise; `means="only"` draws the means alone,
without the individuals and the red ones. A mean is taken at each value
of `x` at which at least half of the individuals of its group are
observed, so it needs individuals measured at the same times, e.g. on
the same days; a group with no such time gets no mean curve. With a
colour covariate on a continuous scale, the means are those of all the
individuals of a panel, in black.

## Examples

``` r
if (interactive() && requireNamespace("shiny", quietly=TRUE)) {
  viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID,
             covariates=c(Genotype, Treatment, Soil), colour=Genotype)
  # step through the plots, with all the plants of a plot together ("Step through" in the app)
  viewcurves(FabaHeights26, x=DAS, y=Height, id=c(Plot_ID, Plant_ID),
             covariates=c(Genotype, Treatment, Soil), colour=Genotype)
}
# the curves and growth rates of all plants, coloured by genotype, line type by treatment, with
# the plants of the steepest increase and decrease between two measurements in red
vc <- viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID,
                 covariates=c(Genotype, Treatment), output="jpeg")
#> Largest increase between successive observations: Plant_ID 39_4 (growth rate 6.38 from DAS 90 to 98)
#> Largest decrease between successive observations: Plant_ID 46_5 (growth rate -7.86 from DAS 83 to 90)

vc$outliers
#>     id direction      rate from to
#> 1 39_4  increase  6.375000   90 98
#> 2 46_5  decrease -7.857143   83 90
# split by treatment and soil, with the mean curve of each genotype
viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID, covariates=Genotype,
           rows=Treatment, cols=Soil, means=TRUE, output="jpeg", outliers=0)
```
