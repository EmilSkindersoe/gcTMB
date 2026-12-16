# Estimates and covariance of the results of maxrate, timeto and auc

Estimates and covariance of the results of maxrate, timeto and auc

## Usage

``` r
# S3 method for class 'estimatesTMB'
coef(object, ...)

# S3 method for class 'estimatesTMB'
vcov(object, ...)
```

## Arguments

- object:

  A maxrateTMB, timetoTMB or aucTMB object, the result of
  [`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  or [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).

- ...:

  Not used; arguments given here give a warning, e.g. an argument of
  gcTMB() by a misplaced parenthesis.

## Value

`coef`: the estimates, one for each curve and quantity (maxrate), level
(timeto) or interval (auc); `vcov`: their covariance matrix.

## See also

[`maxrateTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/maxrateTMB-methods.md),
[`timetoTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/timetoTMB-methods.md)
and
[`aucTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/aucTMB-methods.md)
for their print methods, and
[`confint.maxrateTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.maxrateTMB.md),
[`confint.timetoTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
and
[`confint.aucTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.aucTMB.md)
for their intervals.

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
mr <- maxrate(fit)
coef(mr)
#>       tmax       rate   fraction 
#> 30.7299809  2.5600177  0.4539889 
vcov(mr)
#>                   tmax          rate      fraction
#> tmax      0.4653957003 -0.0105529718 -3.946746e-04
#> rate     -0.0105529718  0.0088633474  7.135775e-04
#> fraction -0.0003946746  0.0007135775  6.055659e-05
```
