# Summaries of the maximum growth rate, times to reach levels and areas under the curves

**Colours:** `options(gcTMB.colour = FALSE)` turns off the colours of
the printed summary (`TRUE` turns them on), as does the environment
variable `NO_COLOR`; they are those of
[`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md):
intercepts yellow, contrasts cyan and interactions magenta.

summary of the results of
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) for
the default curves (no curves and no newdata given) expresses the
estimates of each quantity as the coefficients of
[`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md):
an intercept, the estimate of the curve of the reference levels (the
first level of each categorical covariate); for each other level, its
contrast, the difference to the reference with the other covariates at
their reference levels; and the interactions, differences of these
differences, e.g. for two factors A and B the difference of the contrast
of a level of A between a level of B and the reference of B. With Wald
tests that they are zero, as in
[`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md):
the z value, or the t value with small-sample inference, without
significance stars. By default (`pinteractions=FALSE` in
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md))
the table gives the intercepts and contrasts only: the interactions are
estimated, and the contrasts are those of the full factorial, but they
are neither shown nor tested, and a line says how many there are. With
`pinteractions=TRUE`, the printed table gives the two-way interactions
too; interactions of three or more covariates are left out of it (a line
says how many) and are in `summary(x)$coefficients`.

## Usage

``` r
# S3 method for class 'maxrateTMB'
summary(object, ...)

# S3 method for class 'timetoTMB'
summary(object, ...)

# S3 method for class 'aucTMB'
summary(object, ...)

# S3 method for class 'summary.estimatesTMB'
print(x, digits = max(3L, getOption("digits") - 3L), n = NULL, ...)
```

## Arguments

- object:

  A maxrateTMB, timetoTMB or aucTMB object.

- ...:

  Not used.

- x:

  A summary of one of them.

- digits:

  Integer. Number of significant digits in the printed output.

- n:

  Integer or NULL. The maximum number of coefficients printed, as for
  [`print.summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md).

## Value

A summary.estimatesTMB object: a list with `coefficients`, the table of
estimates, standard errors and tests; `coeftype`, the kind of each row
("intercept", "contrast", "interaction", or "curve" for the estimates of
curves as they are); `order`, the number of covariates of each row's
term (0 for intercepts and curves, 2 for two-way interactions);
`quantity`, the quantity of each row; `contrasts`, TRUE for the
coefficients of the default curves; `reference`, the reference levels;
`pinteractions`, whether the interactions are shown, and `ninteraction`,
the number of them; `held`, the values of the covariates that do not
vary; and the title.

## Details

The coefficients are an exact reparametrisation of the estimates of the
curves, for each quantity: with q the estimates of the curves of all
combinations of the levels and X the design matrix of the full factorial
with treatment contrasts (one row and one column for each curve), the
coefficients are X^-1 q, with covariance X^-1 V X^-T from the covariance
V of q (`vcov`). Because the quantities are nonlinear functions of the
parameters b1-b5, they have interactions also when fform has none, e.g.
`b1 + b2 ~ trt + side`: with `pinteractions=TRUE` the summary gives all
the interactions of the categorical covariates, which reproduce the
estimate of every curve (the print shows those of two covariates), and
small interactions of a model without them show the nonlinearity. They
are often significant and still too small to matter, which is why they
are not shown by default. The time of the maximum growth rate (tmax) is
often the timing parameter b2 itself, so its interactions are exactly 0,
with NaN standard errors and NA tests, when the model has none on b2,
see
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).
Numeric covariates are at their medians in the fitted data, as in the
default curves, and are not in the table.

For curves given by newdata or curves, or with `random=TRUE`, the
summary is the table of the estimates of the curves as they are, one row
for each, with the same tests; contrasts between them, adjusted for
their number, are given by
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).

## See also

[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
for adjusted comparisons of the curves.

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
summary(maxrate(fit))
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and
#> fraction of the asymptote reached at tmax (fraction):
#> Intercepts: the curve of the reference levels (trt = 0.1); contrasts: differences to it.
#> 
#> Coefficients:
#>                       Estimate Std. Error t value Pr(>|t|)
#> tmax:(Intercept)     30.432401   1.448170  21.014  < 2e-16
#> tmax:trt0.3          -1.352474   2.027389  -0.667  0.50552
#> tmax:trt0.5           0.571257   1.970351   0.290  0.77219
#> tmax:trt0.6           1.074494   1.976920   0.544  0.58741
#> tmax:trt0.8           1.299376   1.995014   0.651  0.51564
#> ----------------------------------------------------------
#> rate:(Intercept)      2.441381   0.101635  24.021  < 2e-16
#> rate:trt0.3          -0.014937   0.077560  -0.193  0.84749
#> rate:trt0.5           0.205323   0.082195   2.498  0.01334
#> rate:trt0.6           0.218042   0.083499   2.611  0.00974
#> rate:trt0.8           0.162416   0.083869   1.937  0.05429
#> ----------------------------------------------------------
#> fraction:(Intercept)  0.452281   0.009223  49.036  < 2e-16
#> fraction:trt0.3      -0.005252   0.007927  -0.663  0.50846
#> fraction:trt0.5       0.002059   0.007121   0.289  0.77284
#> fraction:trt0.6       0.003798   0.007042   0.539  0.59024
#> fraction:trt0.8       0.004554   0.007057   0.645  0.51945
#> Unadjusted Wald tests. Adjusted comparisons of the curves: partest().
summary(timeto(fit, c(50, 90)))
#> Times to reach the levels of the asymptote:
#> Intercepts: the curve of the reference levels (trt = 0.1); contrasts: differences to it.
#> 
#> Coefficients:
#>                 Estimate Std. Error t value Pr(>|t|)
#> 50%:(Intercept)  32.6953     1.3905  23.513   <2e-16
#> 50%:trt0.3       -1.1260     1.6863  -0.668    0.505
#> 50%:trt0.5        0.4814     1.6596   0.290    0.772
#> 50%:trt0.6        0.9082     1.6690   0.544    0.587
#> 50%:trt0.8        1.0997     1.6862   0.652    0.515
#> ----------------------------------------------------
#> 90%:(Intercept)  60.2008     2.9024  20.741   <2e-16
#> 90%:trt0.3       -1.2165     1.8225  -0.668    0.505
#> 90%:trt0.5        0.5176     1.7847   0.290    0.772
#> 90%:trt0.6        0.9753     1.7930   0.544    0.587
#> 90%:trt0.8        1.1803     1.8107   0.652    0.515
#> Unadjusted Wald tests. Adjusted comparisons of the curves: partest().
# the estimates of given curves, as they are
summary(maxrate(fit, newdata=data.frame(trt=c("0.1", "0.8"))))
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and
#> fraction of the asymptote reached at tmax (fraction):
#> 
#> Coefficients:
#>                   Estimate Std. Error t value Pr(>|t|)
#> tmax:trt=0.1     30.432401   1.448170   21.01   <2e-16
#> tmax:trt=0.8     31.731777   1.419792   22.35   <2e-16
#> ------------------------------------------------------
#> rate:trt=0.1      2.441381   0.101635   24.02   <2e-16
#> rate:trt=0.8      2.603797   0.106880   24.36   <2e-16
#> ------------------------------------------------------
#> fraction:trt=0.1  0.452281   0.009223   49.04   <2e-16
#> fraction:trt=0.8  0.456835   0.008128   56.20   <2e-16
#> Unadjusted Wald tests that the estimates are zero. Adjusted comparisons of the
#> curves: partest().
```
