# Confidence intervals for the area under the curve

Wald, profile likelihood or parametric bootstrap intervals for the areas
estimated by
[`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).

## Usage

``` r
# S3 method for class 'aucTMB'
confint(
  object,
  parm = NULL,
  level = 0.95,
  method = c("wald", "profile", "boot"),
  nsim = 500,
  seed = NULL,
  boot = NULL,
  ...
)
```

## Arguments

- object:

  An aucTMB object, the result of
  [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).

- parm:

  Character or integer vector, or NULL. Areas, names or positions in
  `coef(object)`; NULL (default) for all of them

- level:

  Numeric between 0 and 1. The confidence level

- method:

  Character string. "wald" for Wald intervals (default), "profile" for
  profile likelihood intervals, or "boot" for parametric bootstrap
  percentile intervals

- nsim:

  Integer. Number of bootstrap simulations

- seed:

  Integer or NULL. Seed for the random number generator of the
  bootstrap; NULL (default) sets no seed

- boot:

  A bootstrap.gcTMB object or NULL. A bootstrap sample of the model from
  [`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  used instead of new simulations; implies `method="boot"`

- ...:

  Further arguments passed to
  [`profile.aucTMB`](https://emilskindersoe.github.io/gcTMB/reference/profile.aucTMB.md)
  or
  [`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md).

## Value

a matrix with the lower and upper confidence limits

## Details

Profile intervals are computed by b1, in which the area is linear, for
the population curves (`random=FALSE`); for the curves of fitted groups,
bootstrap intervals are available, with the random effects of the groups
drawn from their conditional distribution at each bootstrap fit. For the
areas of new curves (`random=TRUE`), whose standard errors include the
variation between groups, Wald intervals are returned with a message.
Wald intervals use t quantiles with small-sample inference
([`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)).

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
a <- auc(fit, from=0, to=84)
confint(a)
#>           2.5 %   97.5 %
#> [0,84] 5838.422 6101.693
confint(a, method="profile")
#> Computing profile confidence intervals ...
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |======================================================================| 100%
#>           2.5 %   97.5 %
#> [0,84] 5842.542 6106.963
```
