# Area under the growth curve between two times

Estimates the area under growth curves between two times, the integral
of the fitted curve, with standard errors by the delta method and
automatic differentiation. The area summarises a whole period of growth
in one number: e.g. the area under the disease progress curve (AUDPC) in
plant pathology, the tumour burden over a period, or the cumulative
biomass.

## Usage

``` r
auc(
  x,
  from = NULL,
  to = NULL,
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

- from, to:

  Numeric vectors. The start and end of the time intervals, recycled to
  the same length: each pair is an interval. By default the range of the
  times in the fitted data. `from` must be below `to`.

- newdata:

  Data frame or NULL. The values of the covariates in fform, one row for
  each growth curve, as an alternative to curves; the time is not
  needed. NULL (default) to use curves; if both are NULL, a curve for
  every combination of the levels of the categorical covariates, with
  the numeric covariates at their medians in the fitted data, as in
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
  With grouping variables of the random effects and `random=TRUE`, the
  curves of fitted groups. The areas are computed for each interval for
  each row, named by the covariate and group values (or by the row names
  of newdata, if set).

- random:

  Logical. FALSE (default): the areas under the population curves of the
  covariates (the mean curves, with all random effects at zero), with
  the precision of their estimates; grouping variables in newdata are
  not used, with a warning. TRUE: the areas under individual curves: the
  rows of newdata with a fitted group have the curve of that group, with
  its predicted random effects; the other rows are new curves, with a
  standard error approximated from the variance of the random effects
  (first order), as in
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).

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
  curves and tests the two-way interactions. The areas are estimated for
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
  element `curves` of the result, see the examples of
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
  A list gives several curves (each matrix paired with an interval); a
  named list names them. An averaged curve is the curve of the averaged
  parameters: as the models are nonlinear, its area is not the average
  of the areas of the separate curves. NULL (default) for the curves of
  newdata, or, if newdata is also NULL, the default curves described
  there.

## Value

An aucTMB object: a list with the estimated areas (`coef`), their
covariance matrix (`vcov`), and what `confint`, `profile` and `partest`
need. The areas are named by the interval, e.g. `[0,60]`, followed by
the name of the curve for curves from `newdata` or named `curves`, e.g.
`[0,60]:trt=0.1`; several unnamed `curves` are numbered.

## Details

The area is the integral of the curve f(t) of
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
from `from` to `to`, in units of the response times units of time: for a
truncated curve (the default of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md))
the curve is zero up to its threshold b4; for the chapmanrichards and
korf curves the intercept b4 is included, b4 (to - from) plus the area
of the growth above it; and the curves on positive times (hill, weibull,
gamma) are zero up to time 0. The area divided by the length of the
interval is the mean response over the interval.

The integral is computed by Gauss-Legendre quadrature, with the interval
split at the points where the curve has a kink (the threshold of a
truncated curve, the start and end of the beta curve, time 0) and at the
times the curve reaches several fractions of its asymptote, so that each
panel is smooth; the result is accurate to about the precision of the
fit. The gradient of the area with respect to b1-b5 is that of the same
quadrature, by automatic differentiation in the TMB template, and gives
the standard error by the delta method.

The area is linear in the asymptote b1 (also when b1 is the maximum
growth rate, `b1type="rate"`, or the adult height of preecebaines), so
that its profile likelihood interval (`confint(..., method="profile")`)
is computed by b1, as that of the rate of
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).

The standard errors with `random=FALSE`, `random=TRUE` and for the
curves of fitted groups are as in
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the areas of the curves.

## See also

[`summary.aucTMB`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
for the areas as intercepts, contrasts and interactions,
[`confint.aucTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.aucTMB.md)
for confidence intervals,
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
# the area under the curve over the period of the data, and from day 20 to 60
a <- auc(fit, from=c(0, 20), to=c(84, 60))
a
#> Areas under the curves between the times [from,to]:
#> 
#>  [0,84]   SE [20,60]   SE
#>    5970 66.7    2969 24.7
confint(a)
#>            2.5 %   97.5 %
#> [0,84]  5838.422 6101.693
#> [20,60] 2920.793 3018.178

# a curve for each treatment level, compared
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
a2 <- auc(fit2, from=0, to=84)
a2
#> Areas under the curves between the times [from,to]:
#> 
#>  trt [0,84]  SE
#>  0.1   5727 110
#>  0.3   5753 108
#>  0.5   6178 112
#>  0.6   6179 113
#>  0.8   6037 113
partest(a2, ratio=TRUE)
#> Differences to the reference of the areas under the curves between the times
#> [from,to]:
#> 
#> interval = [0,84]:
#> Reference: trt=0.1 (estimate 5727, 95% CI 5511 to 5943)
#>  contrast          estimate     SE t.ratio ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1  0.00442 0.0247   0.179  1.00    0.945     1.07  0.9993
#>  trt=0.5 - trt=0.1  0.07579 0.0240   3.157  1.08    1.017     1.14  0.0070
#>  trt=0.6 - trt=0.1  0.07598 0.0240   3.159  1.08    1.017     1.14  0.0069
#>  trt=0.8 - trt=0.1  0.05270 0.0243   2.166  1.05    0.993     1.12  0.1005
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits
#> are those of the ratios.
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 4 comparisons per
#> interval.
#> P value adjustment: single-step (Dunnett) method for 4 tests per interval.
```
