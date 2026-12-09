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

Each parameter that the model uses has a slider, a box to type a value,
a button that sets it to the intercept of the model (the reference
levels of its covariates, or its value fixed in the fit), and the list
of the values the model estimates for it: one for each combination of
the covariates of that parameter in `fform` (e.g.
"Treatment=NotIrrigated" for b5), with the random effects at zero (the
population curves). Choosing one sets the parameter to its value; the
slider and the box then move the parameter freely, also to values
outside those estimated (a typed value outside the slider widens it).
The estimate the parameter is on (within half a step of the slider) is
ticked in the list, and none when it is on none. The lists are open and
can be folded away, and the graphs and the table stay in view while the
parameters are scrolled. The parameters are set independently, so the
app can make curves that no row of the data has, e.g. the asymptote b1
of one genotype with the timing b2 of another. Numeric covariates of
`fform` are at their 10\\ A parameter without covariates has its single
estimate, and a parameter fixed in the fit (e.g. the start of growth b4
= 0, or b5 = 1 for the symmetric curve) is marked as fixed in the model;
its slider still moves it, to show what freeing it could change. The
parameters are on their original scale, as
`predict(type = "parameters")` gives them; b1 is the maximum growth rate
for a fit with `b1type = "rate"`.

The sliders of the sigmoid curves span the asymptote b1 from 1 (from 0
for responses up to 2), the timing b2 from 0 to the last x of the data,
the scale b3 from half to twice its estimates rounded down and up to
whole numbers, and the asymmetry b5 from near 0 to three times its
estimates; the other parameters span their estimates and as much again
on each side. The steps are 1, 2 or 5 times a power of 10, about a 500th
of the range.

The curve (in blue) and its growth rate (in red, as in
[`viewcurves`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md))
are drawn over the range of x in the data, or `xgrid`, with the data in
grey. "Fix the y-axis of the growth rate" keeps the axis of the growth
rate at its range when ticked, so that changes of the rate are seen
against a fixed scale. "Keep as comparison" keeps the current curve,
drawn dashed, so that changing a single parameter shows its effect on
the curve and on its growth rate, and the table under the graphs gives
the two curves at a few times, with their difference. The growth rates
are the derivatives of the curve computed numerically, and the maximum
growth rate and its time in the table are those on the grid of x.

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
