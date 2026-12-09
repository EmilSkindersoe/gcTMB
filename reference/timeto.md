# Time to reach a level of the asymptote

Estimates the times at which growth curves reach a percentage of their
asymptote, or a given response, with standard errors by the delta method
and automatic differentiation.

## Usage

``` r
timeto(
  x,
  level = 50,
  newdata = NULL,
  random = FALSE,
  type = c("relative", "absolute"),
  pinteractions = FALSE,
  curves = NULL
)
```

## Arguments

- x:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- level:

  Numeric vector. Levels in percent of the asymptote b1, between 0 and
  100 (default 50): the time at which the curve reaches p percent of b1,
  e.g. b2 + b3 log(p/(100 - p)) for the logistic curve, b2 - b3
  log(-log(p/100)) for gompertz, and b2 (p/(100 - p))^(1/b3) for hill.
  For the logistic, normal and hill curves without truncation, the time
  of 50 percent is b2. For a curve truncated at the threshold b4 (the
  default of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)),
  the levels are of the truncated curve, the time at which the curve f
  without truncation reaches f(b4) + p/100 (b1 - f(b4)). For the
  chapmanrichards and korf curves, the levels are of the growth above
  the intercept b4, and for preecebaines of the adult height b1. For
  `type="absolute"`, values of the response; the linear model, which has
  no asymptote, has only these.

- newdata:

  Data frame or NULL. The values of the covariates in fform, one row for
  each growth curve, as an alternative to curves; the time is not
  needed. NULL (default) to use curves; if both are NULL, a curve for
  every combination of the levels of the categorical covariates
  (factors, character and logical variables, and numeric ones made
  factors in the formula, e.g. `factor(x)`), with the numeric covariates
  at their medians in the fitted data, see Details. With grouping
  variables of the random effects, the curves of fitted groups, see
  Details. The times are computed at each entry of level for each row,
  named by the covariate and group values (or by the row names of
  newdata, if set).

- random:

  Logical. FALSE (default): the times of the population curves of the
  covariates (the mean curves, with all random effects at zero), with
  the precision of their estimates; grouping variables in newdata are
  not used, with a warning. TRUE: the times of individual curves: the
  rows of newdata with a fitted group (e.g. a plant ID of the data) have
  the curve of that group, with its predicted random effects; the other
  rows (a new or missing level, or no grouping variable in newdata) are
  new curves: the population curve, with a standard error approximated
  from the variance of the random effects (first order), see Details.

- type:

  Character string. "relative" (default) for levels relative to the
  asymptote, or "absolute" for the times at which the curves reach the
  responses in level, on the scale of the response (proportions for
  binomial, beta-binomial and beta). Responses outside the range of a
  curve, between zero and the asymptote, give NA, with a warning.

- pinteractions:

  Logical (p for print). Whether
  [`summary`](https://rdrr.io/r/base/summary.html) and
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  show and test the interactions of the covariates of the default curves
  (no curves and no newdata). FALSE (default): the summary gives the
  intercepts and contrasts, and partest compares the levels of each
  covariate averaged over the others, with equal weights (its main
  effects). TRUE: the summary gives the two-way interactions too (and
  all of them in its `coefficients`), and partest compares all the
  curves and tests the two-way interactions. The times are estimated for
  every combination of the levels either way, also when the model has no
  interactions, as they depend on the parameters nonlinearly:
  pinteractions only sets what is shown and tested.

- curves:

  Numeric matrix, list of matrices, or NULL. Advanced: custom curves as
  linear combinations of the model coefficients, instead of newdata, for
  curves that no row of newdata gives, e.g. a curve averaged over the
  levels of a factor (weight 1/2 on each of two soils) or a weighted mix
  of genotypes. Each matrix has 5 rows (b1-b5) and one column for each
  model coefficient, those of all five parameters, fixed ones included,
  in their order; the matrices of the curves of newdata are in the
  element `curves` of the result, see the examples of `timeto`. A list
  gives several curves (each matrix paired with an entry of level); a
  named list names them. An averaged curve is the curve of the averaged
  parameters: as the models are nonlinear, its time is not the average
  of the times of the separate curves. NULL (default) for the curves of
  newdata, or, if newdata is also NULL, the default curves described
  there.

## Value

A timetoTMB object: a list with the estimated times (`coef`), their
covariance matrix (`vcov`), and what `confint` and `profile` need. The
times are named by the level, e.g. `10%` (relative) or `y=10`
(absolute), followed by the name of the curve for curves from `newdata`
or named `curves`, e.g. `10%:trt=0.1`; several unnamed `curves` are
numbered.

## Details

Without curves and newdata, the curves are those of every combination of
the levels of the categorical covariates of fform and of the random
slopes, with each numeric covariate at its median in the fitted data,
named by these values (the medians rounded to 4 significant digits).
Combinations that are not in the data are included. These are population
curves: the default has no grouping variables of the random effects.

Without random effects, or with `random=FALSE` (the default), the times
are those of the population curves of the covariates, the mean curves
with all random effects at zero, and their standard errors include the
uncertainty of the fixed effects only: the precision of the estimated
times, which shrinks with more data. Grouping variables of the random
effects in newdata are not used then, with a warning.

With `random=TRUE`, the times are those of individual curves. For a
curve of a new group (a level not in the data, a missing level, or no
grouping variable in newdata), the estimate is that of the population
curve, but the standard error also includes the variation of the time
between groups, e.g. between the plants of a genotype: **the standard
error of a new curve is approximated from the variance of the random
effects**, by the delta method to first order at the population curve,
g' V g + h' D h, with the gradients g and h of the time with respect to
the coefficients (covariance V) and to the random effects of a new group
(covariance D,
[`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)),
as in
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).
The approximation can be poor when the random effects are large and the
time depends nonlinearly on the parameters with random effects. For the
times that are parameters of the model, e.g. the time of 50 percent of
the logistic curve without truncation, b2, the standard deviation of the
random effects of that parameter (see
[`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md))
gives the variation between groups directly. With nested random effects,
a row of newdata with only the outer grouping variable, e.g. the plot,
has the curve of that plot and the variance of the random effects of a
new plant within it.

If a row of newdata gives a level of a grouping factor that is in the
fitted data (with `random=TRUE`), the time of that row is for the curve
of the group, with its predicted random effects (the conditional modes),
as in
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md).
These are shrunken towards the population curve, more so for groups with
few observations. Their standard errors include the uncertainty of the
fixed effects and the prediction error of the random effects, from the
joint precision matrix of
[`sdreport`](https://rdrr.io/pkg/TMB/man/sdreport.html). Random effect
terms without a grouping variable in newdata, or with a missing level
(NA) or a level that is not in the fitted data, are treated as above;
the last two with a warning, as in
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).
Profile intervals are not available for the times of fitted groups, see
[`confint.timetoTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md).

## See also

[`summary.timetoTMB`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
for the times as intercepts, contrasts and interactions,
[`confint.timetoTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
for confidence intervals,
[`profile.timetoTMB`](https://emilskindersoe.github.io/gcTMB/reference/profile.timetoTMB.md)

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
# days after sowing at which the plants reach 10%, 50% and 90% of their final height
tt <- timeto(fit, level=c(10, 50, 90))
tt
#> Times to reach the percentages of the asymptote:
#> 
#>   10%    SE  50%    SE  90%   SE
#>  10.8 0.423 32.9 0.911 60.3 2.74
confint(tt)
#>         2.5 %   97.5 %
#> 10%  9.997343 11.66661
#> 50% 31.109239 34.70278
#> 90% 54.875711 65.69606
# the day at which they reach a height of 50
timeto(fit, level=50, type="absolute")
#> Times to reach the responses:
#> 
#>  y=50    SE
#>  28.8 0.336

# a curve for each treatment level
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
timeto(fit2, level=90)
#> Times to reach the percentages of the asymptote:
#> 
#>  trt  90%   SE
#>  0.1 60.2 2.90
#>  0.3 59.0 2.82
#>  0.5 60.7 2.92
#>  0.6 61.2 2.96
#>  0.8 61.4 2.98
# the same, with the curves given in newdata
timeto(fit2, level=90, newdata=data.frame(trt=levels(FabaHeights25$trt)))
#> Times to reach the percentages of the asymptote:
#> 
#>  trt  90%   SE
#>  0.1 60.2 2.90
#>  0.3 59.0 2.82
#>  0.5 60.7 2.92
#>  0.6 61.2 2.96
#>  0.8 61.4 2.98

# advanced: the day at which the curve averaged over the treatments reaches a height of 110, from
# the matrices of the curves of the treatments. It is the curve of the averaged parameters, so
# its time is not the average of the times of the treatments
tr <- timeto(fit2, level=110, type="absolute", newdata=data.frame(trt=levels(FabaHeights25$trt)))
avg <- Reduce(`+`, tr$curves)/length(tr$curves)
timeto(fit2, level=110, type="absolute", curves=list(average=avg))
#> Times to reach the responses:
#> 
#>  curve   y=110   SE
#>  average  61.7 1.74
mean(coef(tr))
#> [1] 63.82707
```
