# Profile likelihood of the area under the curve

Profiles the negative log-likelihood over the area under a curve, by b1,
in which the area is linear, re-optimising the other coefficients.

## Usage

``` r
# S3 method for class 'aucTMB'
profile(fitted, parm = NULL, level = 0.99, maxit = 100, progress = TRUE, ...)
```

## Arguments

- fitted:

  An aucTMB object, the result of
  [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).

- parm:

  Character or integer vector, or NULL. Areas to profile, names or
  positions in `coef(fitted)`; NULL (default) for all of them.

- level:

  Numeric between 0 and 1. The highest confidence level the profiles are
  computed for.

- maxit:

  Integer. Maximum number of steps in each direction

- progress:

  Logical. Show a progress bar over the profiled areas

- ...:

  Not used; arguments given here give a warning.

## Value

a profile.aucTMB object, which has the confint and plot methods of
[`profile.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md)

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
pr <- profile(auc(fit, from=0, to=84))
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |======================================================================| 100%
confint(pr)
#>          2.5 %   97.5 %
#> [0,84] 5842.54 6106.959
```
