# Maximum growth rate and its timing

Estimates the time at which growth curves grow fastest, the inflection
point, the maximum growth rate there, and the fraction of the asymptote
reached at that time, with standard errors by the delta method and
automatic differentiation. Confidence intervals by `confint`: Wald,
profile likelihood or parametric bootstrap intervals.

## Usage

``` r
maxrate(
  x,
  newdata = NULL,
  random = FALSE,
  pinteractions = FALSE,
  curves = NULL
)
```

## Arguments

- x:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- newdata:

  Data frame or NULL. The values of the covariates in fform, one row for
  each growth curve, as an alternative to curves; NULL (default) to use
  curves; if both are NULL, a curve for every combination of the levels
  of the categorical covariates, with the numeric covariates at their
  medians in the fitted data, as in
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
  With grouping variables of the random effects, the curves of fitted
  groups, see Details. The estimates are named by the covariate and
  group values (or by the row names of newdata, if set).

- random:

  Logical. FALSE (default): the population curves of the covariates (the
  mean curves, with all random effects at zero), with the precision of
  their estimates; grouping variables in newdata are not used, with a
  warning. TRUE: individual curves: the rows of newdata with a level of
  a grouping variable in the fitted data (e.g. a plant ID of the data)
  have the curve of that group, with its predicted random effects; the
  other rows (a new or missing level, or no grouping variable) are new
  curves: the population curve, with a standard error approximated from
  the variance of the random effects (first order), see Details.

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
  curves and tests the two-way interactions. The maximum growth rates
  are estimated for every combination of the levels either way, also
  when the model has no interactions, as they depend on the parameters
  nonlinearly: pinteractions only sets what is shown and tested.

- curves:

  Numeric matrix, list of matrices, or NULL. Advanced: custom curves as
  linear combinations of the model coefficients, instead of newdata, for
  curves that no row of newdata gives, e.g. a curve averaged over the
  levels of a factor (weight 1/2 on each of two soils) or a weighted mix
  of genotypes. Each matrix has 5 rows (b1-b5) and one column for each
  model coefficient, those of all five parameters, fixed ones included,
  in their order; the matrices of the curves of newdata are in the
  element `curves` of the result, see the examples of
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
  A list gives several curves; a named list names them. An averaged
  curve is the curve of the averaged parameters: as the models are
  nonlinear, its maximum growth rate is not the average of the maximum
  growth rates of the separate curves. NULL (default) for the curves of
  newdata, or, if newdata is also NULL, the default curves described
  there.

## Value

A maxrateTMB object: a list with the estimates (`coef`), their
covariance matrix (`vcov`), and what `confint` and `profile` need. The
estimates are named `tmax`, `rate` and `fraction`, followed by the name
of the curve for curves from `newdata` or named `curves`, e.g.
`rate:trt=0.1`; several unnamed `curves` are numbered.

## Details

With `random=FALSE` (the default), the curves are the population curves
of the covariates, the mean curves with all random effects at zero, and
the standard errors include the uncertainty of the fixed effects only:
the precision of the estimates, e.g. of the maximum growth rate of a
genotype, which shrinks with more data. Grouping variables of the random
effects in newdata are not used then, with a warning. Without curves and
newdata, the curves are those of every combination of the levels of the
categorical covariates, with each numeric covariate at its median, as in
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).

**The timing is often a parameter itself.** For many curves the time of
the maximum growth rate is the timing parameter b2 itself, as b2 is
defined as that timing, or b2 plus a term in b3 and b5 for asymmetric
curves. When b3 and b5 do not differ between the curves and b2 has the
identity link, tmax is then linear in the coefficients of b2, and in a
model without interactions on b2 (e.g. `b2 ~ Genotype + Treatment`) its
interactions in
[`summary.maxrateTMB`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
(with `pinteractions=TRUE`) are exactly 0, with a standard error of 0 or
NaN up to rounding, and so an NA (or meaningless) test; its contrasts
are the coefficients of b2. This is expected: unlike the rate and the
fraction, which depend on the parameters nonlinearly, tmax has no
interactions the model does not have.

With `random=TRUE`, the curves are individual curves. A curve of a new
group (a level not in the data, a missing level, or no grouping variable
in newdata) has the estimates of the population curve, and its standard
errors also include the variation between groups, e.g. between the
plants of a genotype: **the standard error of a new curve is
approximated from the variance of the random effects**, by the delta
method to first order, as in
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
With q(b) an estimate as a function of the linear predictors b of b1-b5,
and u the random effects of a new group with covariance D
([`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)),
its variance is g' V g + h' D h: g is the gradient of q with respect to
the coefficients (covariance V), and h = Z' g its gradient with respect
to u, with Z the columns of the random effects (1 for an intercept, the
covariate of a slope, from newdata), both at the population curve (u =
0). The approximation can be poor with large random effects on a
parameter that q depends on nonlinearly. The variation of the maximum
growth rate between groups is estimated directly, by the likelihood,
with `b1type="rate"` in
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md): b1
is then the maximum growth rate, and the standard deviation of its
random effects
([`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md))
is that variation; for the logistic curve without truncation, the same
holds for its timing b2. Profile and bootstrap intervals are not
available for the curves of new groups (Wald intervals are returned with
a message), and
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the curves without the variance of the random effects. With
nested random effects, a row with only the outer grouping variable, e.g.
the plot, has the curve of that plot and the variance of the random
effects of a new plant within it.

If a row of newdata gives a level of a grouping factor that is in the
fitted data (with `random=TRUE`), e.g.
`newdata=data.frame(Plant_ID="46_5")`, its curve is the curve of that
group, with its predicted random effects (the conditional modes), as in
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
and
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
These are shrunken towards the population curve, more so for groups with
few observations. The standard errors then include the uncertainty of
the fixed effects and the prediction error of the random effects, from
the joint precision matrix of
[`sdreport`](https://rdrr.io/pkg/TMB/man/sdreport.html). A missing level
(NA), or a level that is not in the fitted data, gives the population
curve for that term, with a warning. Profile intervals are not available
for the curves of fitted groups; `confint` returns Wald intervals for
them, and bootstrap intervals with `method="boot"`.

For each curve, `maxrate` gives

- `tmax`: the time of the maximum growth rate, the inflection point of
  the curve;

- `rate`: the maximum growth rate, the slope of the curve at `tmax`, in
  units of the response per unit of time;

- `fraction`: the fraction of the asymptote b1 reached at `tmax`, how
  much of the growth has occurred when the growth is fastest.

For the logistic (Richards), hill and symmetric weibull and gompertz
curves these have closed forms; for the gompertz and weibull curves with
an asymmetry b5 different from 1 the inflection point is the root of an
equation, see the vignette. The hill and weibull curves have an
inflection point at a positive time only for b3 b5 \> 1; otherwise they
grow fastest at t = 0, with an unbounded rate for the hill curve, and
the results are NA. The linear model grows at the constant rate b1,
without an inflection point: its `tmax` and `fraction` are NA.

A truncated curve (the default of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md), at
b4 = 0) is the curve without truncation, f(t), shifted down to zero at
its threshold b4 and rescaled, b1 (f(t) - f(b4))/(b1 - f(b4)) beyond b4.
It has its maximum growth rate at the inflection point of the curve
without truncation if that is after the threshold, and otherwise just
after the threshold, where the slope jumps from zero: then `tmax` is b4
and `fraction` zero. For the logistic curve, truncated by default, the
inflection point is still at b2 (when b2 \> b4), but the maximum growth
rate is b1/(4 b3) divided by 1 - f(b4)/b1, larger than that of the curve
without truncation, and the fraction of the asymptote reached then is
below one half. The closed forms of the logistic curve without
truncation, `rate` = b1/(4 b3) and `fraction` = 1/2, hold only with
`truncated=FALSE`. The same holds for the curves of fitted groups, with
their own b1-b4.

The standard errors are by the delta method, with the derivatives of the
quantities with respect to the parameters of the curves by automatic
differentiation in a TMB template. Where the inflection point is the
root of an equation (the gompertz, weibull, normal and gamma curves with
an asymmetry b5 different from 1), the root is found numerically and
Newton steps from it on the tape of automatic differentiation give the
exact derivatives of the implicit function. Profile intervals are
available for `tmax` (by b2, unless the curve is at its threshold) and
`rate` (by b1); for `fraction`, which depends on the shape of the curve
only, `confint` returns Wald intervals with a message for
`method="profile"`.

## See also

[`summary.maxrateTMB`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
for the estimates as intercepts, contrasts and interactions,
[`confint.maxrateTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.maxrateTMB.md)
for confidence intervals,
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
mr <- maxrate(fit)
mr
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and
#> fraction of the asymptote reached at tmax (fraction):
#> 
#>  tmax    SE rate     SE fraction      SE
#>  30.7 0.682 2.56 0.0941    0.454 0.00778
confint(mr, method="wald")
#>               2.5 %     97.5 %
#> tmax     29.3846302 32.0753316
#> rate      2.3743556  2.7456798
#> fraction  0.4386425  0.4693352

# the Richards curve, with an estimated asymmetry
fitr <- gcTMB(Height ~ DAS, data=FabaHeights25, fix=c(b5=FALSE), link=c(b5="log"))
maxrate(fitr)
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and
#> fraction of the asymptote reached at tmax (fraction):
#> 
#>  tmax   SE rate     SE fraction     SE
#>  30.7 3.03 2.56 0.0957    0.452 0.0854

# a curve for each treatment level
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
maxrate(fit2)
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and
#> fraction of the asymptote reached at tmax (fraction):
#> 
#>  trt tmax   SE rate     SE fraction      SE
#>  0.1 30.4 1.45 2.44 0.1016    0.452 0.00922
#>  0.3 29.1 1.43 2.43 0.0997    0.447 0.01029
#>  0.5 31.0 1.38 2.65 0.1075    0.454 0.00857
#>  0.6 31.5 1.39 2.66 0.1081    0.456 0.00821
#>  0.8 31.7 1.42 2.60 0.1069    0.457 0.00813

# the curves of two fitted plants, with their predicted random effects
fitre <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
mrp <- maxrate(fitre, newdata=data.frame(Plant_ID=c(6, 7)), random=TRUE)
mrp
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and
#> fraction of the asymptote reached at tmax (fraction):
#> 
#>  Plant_ID tmax    SE rate     SE fraction      SE
#>  6        30.6 0.264 2.71 0.0532    0.453 0.00305
#>  7        30.6 0.264 2.49 0.0510    0.453 0.00305
#> 
#> Curves of fitted groups, with their predicted random effects.
confint(mrp)
#>                          2.5 %     97.5 %
#> tmax:Plant_ID=6     30.0957231 31.1287388
#> rate:Plant_ID=6      2.6103240  2.8188725
#> fraction:Plant_ID=6  0.4474963  0.4594599
#> tmax:Plant_ID=7     30.0957231 31.1287388
#> rate:Plant_ID=7      2.3949056  2.5947733
#> fraction:Plant_ID=7  0.4474963  0.4594599
```
