# Autocorrelation function of the residuals

The empirical autocorrelation function (ACF) and partial autocorrelation
function (PACF) of the residuals of a fit within its groups, at integer
lags, as `ACF()` of the package nlme, with the autocorrelations of the
fitted correlation structure for comparison. They help to choose the
orders of
[`corARMA`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
(Box and Jenkins): the PACF of an AR(p) process is zero beyond lag p,
and the ACF of an MA(q) process beyond lag q; ARMA(p, q) with both p and
q positive shows neither cut off. Of the normalized residuals, the ACF
and PACF are near zero at all lags when the correlation structure
describes the correlation of the residuals.

## Usage

``` r
ACF(object, ...)

# Default S3 method
ACF(object, ...)

# S3 method for class 'gcTMB'
ACF(
  object,
  maxLag = NULL,
  resType = c("pearson", "normalized", "response"),
  form = NULL,
  ...
)

# S3 method for class 'gcTMBACF'
print(x, digits = 3, ...)

# S3 method for class 'gcTMBACF'
plot(x, y, ...)
```

## Arguments

- object:

  A gcTMB object.

- ...:

  Not used.

- maxLag:

  Integer or NULL. The largest lag. NULL (default): 10 log10(N/m) for N
  observations in m groups (as
  [`acf`](https://rdrr.io/r/stats/acf.html)), at most the largest lag of
  the data.

- resType:

  Character string. The residuals: "pearson" (default), "normalized"
  (decorrelated by the correlation structure of the fit) or "response".

- form:

  One-sided formula or NULL. The lags and the groups, as the form of a
  correlation structure: `~ time | group`, or `~ 1 | group` for
  positions. NULL: see Details.

- x:

  A gcTMBACF object, the result of `ACF`.

- digits:

  Integer. Number of decimals.

- y:

  Not used.

## Value

An object of class `gcTMBACF`: a data frame with the columns `lag`,
`ACF`, `PACF` (NA at lag 0), `n` (the pairs of residuals at the lag) and
`fitted` (the autocorrelation of the correlation structure of the fit at
the lag; NA when it has none, other lags, or for the normalized
residuals), with the attributes `resType` and `form`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it.

`plot` returns a ggplot object: the ACF and PACF as bars, with the
bounds as dashed lines and, in the ACF panel, the autocorrelations of
the fitted correlation structure as points.

## Details

The lag of two observations of a group is the difference of their times,
which must then be integers (e.g. days), or the difference of their
positions within the group in the order of the time of the model (`form`
without a time, e.g. `~ 1 | Plant_ID`). By default, the form of the
correlation structure of the fit for `corAR1` and `corARMA`, whose lags
are those of the fit; otherwise the positions within the groups of the
correlation structure, or of the random effects (the term with the most
levels). Since the plants are measured at the same times, positions are
often the natural lags; with gaps between the times, the lags in time
are those of the structures in time.

The autocorrelation at lag k is the mean of the products of the
residuals k apart within the groups, divided by the mean square of the
residuals, pooled over the groups as in nlme. The PACF follows from the
ACF by the Durbin-Levinson recursion (Yule-Walker equations). The bounds
of the plot are plus and minus 1.96/sqrt(n) for the n pairs at each lag,
the approximate 95\\ autocorrelation of uncorrelated residuals. For
distances that are not integers, or in space, use the semivariogram,
`plot(fit, type = "correlation")`.

## References

Box, G.E.P., Jenkins, G.M., Reinsel, G.C. and Ljung, G.M. (2015). Time
Series Analysis: Forecasting and Control, 5th edition. Wiley, Hoboken.

Pinheiro, J.C. and Bates, D.M. (2000). Mixed-Effects Models in S and
S-PLUS. Springer, New York.

## See also

[`corARMA`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
[`plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)
with `type="correlation"` for the semivariogram.

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
a <- ACF(fit, form=~ 1 | Plant_ID)
a
#> Autocorrelation of the pearson residuals, lags in positions within Plant_ID
#> 
#>  lag    ACF   PACF bound pairs
#>    0  1.000     NA 0.139   200
#>    1  0.188  0.188 0.148   175
#>    2 -0.303 -0.350 0.160   150
#>    3 -0.400 -0.304 0.175   125
#>    4 -0.463 -0.560 0.196   100
#>    5 -0.193 -0.637 0.226    75
#>    6  0.402 -0.593 0.277    50
#>    7  0.859  0.544 0.392    25
#> 
#> bound: 1.96/sqrt(pairs), the approximate 95% limit of an autocorrelation of
#> uncorrelated residuals.
plot(a)
```
