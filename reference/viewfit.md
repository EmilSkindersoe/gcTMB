# Explore the parameters of a fitted growth curve

`viewfit` opens an app to change the parameters b1-b5 of a fitted model
by hand and see what the curve and its growth rate do. It is meant to
judge whether an effect matters in practice, on top of being
significant: e.g. whether a clearly significant treatment effect on the
asymmetry b5 changes the curve by more than a fraction of a centimetre.

## Usage

``` r
viewfit(fit, xgrid = NULL)
```

## Arguments

- fit:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- xgrid:

  Numeric vector or NULL. The x values at which the curves are drawn;
  NULL (default) for 200 values over the range of x in the data.

## Value

A shiny app object (print it, or run it with
[`shiny::runApp`](https://rdrr.io/pkg/shiny/man/runApp.html)), as
[`viewcurves`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md).
It needs the package shiny.

## Details

Each parameter that the model uses has a slider and a choice of the
values the model estimates for it: one for each combination of the
covariates of that parameter in `fform` (e.g. "Treatment=NotIrrigated"
for b5), with the random effects at zero (the population curves).
Choosing one sets the slider to its value; the slider then moves the
parameter freely, also to values outside those estimated. The list of
the estimates folds away under the slider (it starts open for three
values or fewer), and the graphs and the table stay in view while the
parameters are scrolled. The parameters are set independently, so the
app can make curves that no row of the data has, e.g. the asymptote b1
of one genotype with the timing b2 of another. Numeric covariates of
`fform` are at their 10\\ single estimate, and a parameter fixed in the
fit (e.g. the start of growth b4 = 0, or b5 = 1 for the symmetric curve)
is marked as fixed in the model; its slider still moves it, to show what
freeing it could change. The parameters are on their original scale, as
`predict(type = "parameters")` gives them; b1 is the maximum growth rate
for a fit with `b1type = "rate"`.

The curve and its growth rate are drawn over the range of x in the data,
or `xgrid`, with the data in grey. "Keep as comparison" keeps the
current curve, drawn dashed, so that changing a single parameter shows
its effect on the curve and on its growth rate, and the table under the
graphs gives the two curves at a few times, with their difference. The
growth rates are the derivatives of the curve computed numerically, and
the maximum growth rate and its time in the table are those on the grid
of x.

## See also

[`viewcurves`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
for the observed curves,
[`plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)
for the fitted curves with their confidence bands,
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
for tests of the effects.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- gcTMB(Height ~ DAS, fform = b1 + b5 ~ Treatment, data = FabaHeights25,
             start = c(b5 = 1), fix = c(b5 = FALSE))
viewfit(fit)
} # }
```
