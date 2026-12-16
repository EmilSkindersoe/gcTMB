# Plots of gcTMB models: validation, fitted curves, variance function and correlation structure

Validation plots of the residuals (`type="validation1"`, the default):
residuals against the fitted values, residuals against x (e.g. time) and
a normal QQ plot of the residuals, side by side (the data with the
fitted curves are `type="curves"`). Validation plots of the random
effects (`type="validation2"`, models with random effects only): normal
QQ plots of the predicted random effects. Fitted curves
(`type="curves"`): for models with random effects, three panels with one
legend, the data with the curves of the individuals, the population
curves of the fixed effects alone, and the growth rates of the
population curves; for models without random effects, two panels, the
data with the fitted curves and their growth rates. Several types, e.g.
`type=c("validation1", "validation2")`, are drawn each on a page of its
own: in a new window on a screen device, as a new page of the plot pane
in RStudio and Positron (step through them with its arrows), and on a
new page of a file device such as
[`pdf()`](https://rdrr.io/r/grDevices/pdf.html). The residual standard
deviation (`type="variance"`) and the semivariogram of the residuals
(`type="correlation"`) show the variance function and the correlation
structure of the fit next to what the residuals show, and, for a fit
without one, whether it needs one. The graphs are ggplot2 graphs.

## Usage

``` r
# S3 method for class 'gcTMB'
plot(
  x,
  type = c("validation1", "validation2", "curves", "variance", "correlation"),
  which = 1:3,
  outliers = 1,
  residuals = NULL,
  random = TRUE,
  xgrid = NULL,
  form = NULL,
  ncol = NULL,
  seed = NULL,
  draw = TRUE,
  ...
)
```

## Arguments

- x:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- type:

  Character vector, one or more of "validation1" (default) for the
  validation plots of the residuals; "validation2" for the normal QQ
  plots of the predicted random effects; "curves" for the data with the
  curves of the individuals, the population curves and their growth
  rates in three panels with one legend; "variance" for the residual
  standard deviation of the variance function against x; "correlation"
  for the semivariogram of the residuals with the one of the correlation
  structure

- which:

  Integer vector, a subset of 1:3. The validation plots of
  `type="validation1"` to draw: 1 residuals against fitted values, 2
  residuals against x, 3 normal QQ plot of the residuals

- outliers:

  Non-negative integer, TRUE or FALSE. A number: the number of
  observations with the largest absolute residuals labelled in the
  graphs of `type="validation1"`, and the number of levels with the
  largest absolute random effects labelled in each QQ plot of
  `type="validation2"`; 0 for none. TRUE: the observations that a
  Bonferroni outlier test flags, see Details, and the largest random
  effect of each QQ plot (as 1). FALSE: none, as 0. Default 1. The same
  argument of
  [`viewcurves`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  counts the individuals with the steepest increase and decrease between
  successive observations.

- residuals:

  Character string or NULL. Residual type of the validation plots, see
  [`residuals.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md):
  "quantile", "pearson", "response" or "normalized" (decorrelated by the
  correlation structure of the fit, see
  [`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)).
  NULL (default) for "normalized" with the gaussian and lognormal
  families and "quantile" with the other families. For the lognormal
  family the quantile and pearson residuals are both the standardised
  residuals of log(y), so the normalized residuals differ from them only
  by the decorrelation and suit the scatter plots and the QQ plot alike

- random:

  Logical, or the names of grouping factors of the random effects. If
  TRUE (default), residuals and fitted values of the validation plots
  include the predicted random effects, and the curves plot draws the
  curve of each individual (each combination of the grouping variables).
  With the names of grouping factors, only the random effect terms of
  these factors: e.g. `random="Plot_ID"` for the curves of the plots
  with plants nested in plots (`1 | Plot_ID/Plant_ID`), and
  `random=c("Plot_ID", "Plant_ID")` for the curves of the plants, see
  [`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md).
  FALSE for none: residuals around the population curves, and the curves
  plot without the curves of the individuals.

- xgrid:

  Numeric vector or NULL. The values of x (the variable on the
  right-hand side of the formula of the fit, e.g. the time) at which the
  curves are drawn, e.g. `seq(0, 61, by=0.1)` to draw them from x = 0;
  NULL (default) for 200 values over the range of the observed x. The
  former name `times` still works, with a warning. Also the x values of
  the variance plot.

- form:

  One-sided formula or NULL. The distances and groups of the
  semivariogram of `type="correlation"`, as the form of a correlation
  structure (see
  [`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)),
  e.g. `~ DAS | Plant_ID`, or `~ X + Y | Plot` for distances in space;
  NULL (default) for the form of the correlation structure of the fit,
  or without one the x of the model within the finest grouping factor of
  the random effects. With another form than that of the structure, its
  semivariogram is not drawn

- ncol:

  Integer or NULL. Number of columns of the page of the validation
  plots; NULL (default) for one row, e.g. `ncol = 1` for one column

- seed:

  Integer or NULL. Seed for the randomised quantile residuals, which for
  the discrete families are random; it has no effect for the continuous
  families. NULL (default) sets no seed: the draws continue from the
  current state of the random number generator

- draw:

  Logical. If FALSE, the graphs are returned without drawing them

- ...:

  Not used; arguments given here give a warning.

## Value

a list of ggplot objects, invisibly, for changing or drawing single
graphs: fitted_plot, time_plot and qq_plot for "validation1", ranef_plot
for "validation2", variance_plot, correlation_plot, and curves_plot for
the curves plot (with `type="curves"`, one graph with the panels as
facets)

## Details

The `outliers` observations with the largest absolute residuals, the
ones closest to being outliers, are drawn as black points with a crimson
ring and labelled in the graphs of `type="validation1"`: in models with
random effects by their individual, their level of the finest grouping
factor of the random effects (the one with the most levels, e.g. the
plant of plants nested in plots), and otherwise by their row name in the
data. With `outliers=TRUE`, the observations labelled are those of a
Bonferroni outlier test at the level 0.05, as `outlierTest` of the car
package: those whose absolute residual exceeds the 1 - 0.05/(2n)
quantile, for n observations, of the t distribution on n - p degrees of
freedom (p the estimated parameters, with those of the variance and
correlation) for the gaussian and lognormal families, whose residual
scale is estimated, and of the standard normal distribution for the
other families, whose quantile residuals are standard normal under the
model; none if no observation is flagged. The test uses the residuals
drawn, or the default ones for `residuals="response"`. Unlike
outlierTest, it uses the residuals of the fit to all the observations,
not those of fits without each observation, so an outlier that pulls the
fit towards itself is flagged a little less readily. In the QQ plots of
the random effects (`type="validation2"`), the levels with the largest
absolute random effects of each plot are labelled by their level.

The points are more transparent the more of them a graph has (an opacity
of about 8/sqrt(n) for n points, between 0.05 and 0.8), so that where
many points overlap, e.g. on the line of a QQ plot, the graph is darker,
and a few points off the line stand out from many on it.

By default the gaussian and lognormal families show the normalized
residuals, which are independent standard normal under the model also
with a correlation structure, and the other families show the randomised
quantile residuals. The randomised quantile residuals are standard
normal under the model for all families, so the QQ plot is compared with
the identity line; for the discrete families they are drawn uniformly
within the jump of the distribution function at each observation, and
`seed` makes the plots reproducible. For `residuals="response"`, the QQ
plot line goes through the quartiles. The Pearson and response residuals
of the families other than gaussian and lognormal are not normally
distributed under the model, so their QQ plot is drawn with a warning. A
lowess smoother (crimson) shows trends of the residuals against the
fitted values and time.

The simulations of
[`simulate.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
can also be used for simulation-based residuals, e.g. with
`createDHARMa()` of the package DHARMa; with `random=FALSE`, the
simulations are conditional on the predicted random effects, as the
residuals of these plots.

The QQ plots of the random effects (`type="validation2"`) show the
predicted random effects of each parameter and grouping factor, with a
row for each grouping factor, in the order of the random effect terms
(for nested factors, e.g. `1 | Plot/Plant`, the finest first), and a
column for each parameter; a parameter without random effects at a
grouping factor leaves its panel empty. They are shrunk towards zero, so
their spread is smaller than the estimated standard deviation, and with
few groups they say little about the normality of the random effects.

The curves plot shows the data with the fitted curves at the x values of
`xgrid`, by default over the range of the observed x: for models with
random effects, the curve of each individual (each combination of the
grouping variables of the random effects) with its predicted random
effects, and the population curves, with the random effects at zero, as
thick lines for each combination of the covariates of the fixed effects
(`fform`). With `type="curves"`, the population curves are in a panel of
their own, with their 95\\ method, see
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)),
next to the data and the curves of the individuals, and both panels
share the colours and the legend. The last panel shows the growth rates
of the population curves, the derivative of the mean in time, with their
95\\ delta method, from `predict(deriv=1, interval="confidence")` (see
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)),
as the rate of
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
at the time of the maximum. Both bands need the covariance matrix of the
estimates: for a model fitted with
`control=gcTMBcontrol(sdreport=FALSE)`, the plot computes it once, with
a warning, as it takes about as long as in the fit. Points and curves
are coloured by these covariates. With two or more covariates, the one
with the fewest values (at most 6; the first in alphabetical order on a
tie) sets the line type of the curves and the shape of the points, in
one legend, and the others the colour. A single numeric covariate of the
colour is shown on a continuous colour scale.

**Population curves of a numeric covariate.** A numeric covariate has no
levels to draw a population curve for, so the plot draws three: at the
10\\ covariate in the observations (rounded to three significant
digits), i.e. for a low, a typical and a high value. The subtitle of the
plot says so. Other values are drawn with
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
and `newdata`, as in
[`vignette("fixed-random-effects")`](https://emilskindersoe.github.io/gcTMB/articles/fixed-random-effects.md).

The covariates of an individual are taken from its first observation.

**Variance function.** `type="variance"` draws the residual standard
deviation \\\sigma g\\ of the variance function (see
[`varFunc`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md))
against x at the x values of `xgrid`, for the population curves, with
the random effects at zero: for `fitted(.)` the covariate is the
population curve at x, and for `rate(.)` its growth rate. There is a
line for each combination of the covariates of the fixed effects and of
the grouping variables of the variance function (numeric covariates at
their 10\\ variance function the line is the constant \\\sigma\\. A
variance function of another numeric variable of the data, e.g.
`varPower(form=~ Temperature)`, is drawn against that variable, with
`xgrid` its values. With a variance for each value of x, e.g.
`varIdent(form=~ 1 | DAS)`, the standard deviations are drawn at the
observed values of x (those of `xgrid` only, if given). The points are
the empirical standard deviations of the residuals, the root mean square
of the residuals with the random effects, for each value of x (with more
than 30 values, in 10 bins of about equal numbers of observations) and
each line of the categorical variables, sized by the number of
observations; the residuals are on the scale of the variance function
(log(y) for the lognormal family) and scaled to unit weight. The
variance plot is for the gaussian and lognormal families.

**Correlation structure.** `type="correlation"` draws the empirical
semivariogram of the residuals, as `Variogram()` of the package nlme:
for the pairs of observations of the same group at the distance d (in
time, or in space), half the mean of the squared difference of their
residuals, \\\gamma(d) = E(r_i - r_j)^2/2\\, which for residuals of
variance 1 is \\1 - cor(d)\\. Each distance is a bin when there are at
most 20 of them (e.g. the lags between measurement days), and otherwise
20 bins of about equal numbers of pairs; the points are sized by the
number of pairs. The distances and the groups are those of the
correlation structure of the fit, of the form given in `form`, or
without either, the x of the model within the groups of the finest
grouping factor of the random effects.

How to read it. The residuals are those with the random effects
(conditional on the curve of each individual) and scaled by the variance
function, so that without correlation every pair has \\\gamma(d) = 1\\,
the dashed line; the shift of a whole curve belongs to the random
effects, and the semivariogram shows what is left within the curves.

- The first panel, the Pearson residuals: points below 1 at short
  distances mean that close residuals are more alike than distant ones
  (positive autocorrelation). The height that the points approach at
  distance zero is the nugget, the share of the residual variance that
  is not correlated (e.g. measurement error), and the distance at which
  they reach 1 is the range of the correlation. Points about 1 at all
  distances: the residuals are uncorrelated, and no correlation
  structure is needed. Points above 1 at the larger distances point to a
  trend left in the residuals (the curve or the variance function misses
  something) or to negative correlation, rather than to a correlation
  structure. With a correlation structure, its semivariogram \\1 -
  cor(d)\\ (with its nugget) is drawn as a line over the points: where
  it runs through them, it describes the correlation.

- The second panel, drawn only with a correlation structure, the
  normalized residuals: the residuals with the correlation of the fitted
  structure taken out (each residual decorrelated from the others of its
  group by the structure, see
  [`residuals.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)),
  so that they are uncorrelated if the structure is right. Then their
  points lie about 1 at all distances. Points still below 1 at short
  distances: the structure takes out too little of the correlation (e.g.
  too short a range); points above 1 at short distances: it takes out
  too much (too strong or too long a correlation). Without a correlation
  structure the normalized residuals are the Pearson residuals, so the
  first panel is the whole check.

## Examples

``` r
fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
# validation plots of the residuals, with the curves last
plot(fit)

# QQ plots of the predicted random effects
plot(fit, type="validation2")

# the data with the curves of the plants, and the population curve, from sowing
plot(fit, type="curves", xgrid=seq(0, 61, by=0.1))

# a single graph, changed
p <- plot(fit, which=2, draw=FALSE)
p$time_plot + ggplot2::labs(x="Days after sowing")

# \donttest{
# by treatment, with the confidence intervals of the population curves and their growth rates
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fitt <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
plot(fitt, type="curves")

# the three plants with the largest residuals labelled
plot(fit, outliers=3)

# counts: the randomised quantile residuals are reproducible with a seed
fitp <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
plot(fitp, seed=1)

# the residual standard deviation, and the semivariogram of the residuals of the plants
fitv <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25, variance=varPower())
plot(fitv, type="variance", xgrid=seq(0, 61, by=0.5))

plot(fitv, type="correlation")

# }
```
