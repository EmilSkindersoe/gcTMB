# Starting values for a gcTMB model

Computes starting values for the fixed-effect parameters of a growth
curve, which can be inspected, modified, and passed to the `start`
argument of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

## Usage

``` r
gcTMBstart(
  form,
  fform = NULL,
  rform = NULL,
  data,
  start = NULL,
  fix = NULL,
  weights = NULL,
  family = "gaussian",
  model = "logistic",
  truncated = TRUE,
  link = NULL,
  b1type = c("asymptote", "rate"),
  method = "lm",
  gsl = NULL,
  gsu = NULL,
  gsn = NULL
)
```

## Arguments

- form:

  Formula, with the names of the response and the explanatory variable x
  (usually time), e.g. `weight ~ day`, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- fform:

  Formula, list of formulas, or NULL. Fixed effects for the model
  parameters: a formula of the form b1 + b2 ~ Treatment, or a list of
  such formulas, e.g. list(b1 ~ Treatment, b2 ~ Treatment + Site).
  Parameters not listed have a single intercept (~ 1); NULL (default)
  gives every parameter a single intercept. A list of five right-hand
  side formulas, one for each of b1-b5 (X1 = ~ 1, ..., X5 = ~ 1), is
  also accepted.

- rform:

  Formula, list of formulas, or NULL. Random effects, as in
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md);
  only used by method "grid" when the grid includes the variances of the
  random effects or sigma, see Details. NULL (default) for none.

- data:

  Data frame. Observations with missing values in the variables of the
  model or in the weights are left out.

- start:

  Numeric vector, list or NULL. Starting values for each model
  coefficient, as in
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).
  Only NA entries are replaced; NULL (default) computes all of them. Of
  a start list, the coefficients (`fixef`) are used, and `VarCorr` and
  `sigma` only by a grid over the variances of the random effects or
  sigma, for the entries that are not searched.

- fix:

  Logical vector or NULL. A vector with the same length as start. If
  TRUE, a model coefficient is fixed to the starting value. NULL
  (default) fixes only the parameters that are fixed by default. The
  threshold b4 and the asymmetry b5 are fixed by default, at 0 and 1
  unless given in start (the intercept b4 of chapmanrichards and korf at
  1.3; the rates b4 and b5 of preecebaines are estimated);
  fix=c(b4=FALSE) or fix=c(b5=FALSE) estimates them. Without truncation,
  b4 is not used and always fixed, at 0 unless given in start.

- weights:

  Numeric vector or NULL. Weights, one for each row of data; NULL
  (default) for a weight of 1 for every row.

- family:

  Character string. The distribution of the response, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- model:

  Character string. The growth model: "logistic", "gompertz", "hill",
  "weibull", "beta", "beta_capped", "normal", "gamma",
  "chapmanrichards", "korf", "preecebaines" or "linear", see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- truncated:

  Logical. If TRUE (default), the curve is truncated at a threshold b4,
  by default fixed at 0, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- link:

  Named character vector or NULL. Links of the parameters b1-b5; NULL
  (default) for the default links, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- b1type:

  Character string. The meaning of b1, "asymptote" (default) or "rate"
  for the maximum growth rate, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- method:

  Character string. One of "lm" or "grid".

- gsl:

  Numeric vector, list or NULL. Lower bounds of the grid search, in the
  form of start: the coefficients (on the scale of their links, e.g. the
  rate 1/b3 for b3 with the inverse link), or a list with `fixef`,
  `VarCorr` (variances of the random effects) and `sigma`, see Details.
  NA, or NULL (default) for all parameters, for no bound: the default
  ranges of b2 and b3, and no search of the other parameters.

- gsu:

  Numeric vector, list or NULL. Upper bounds of the grid search, in the
  same form as gsl.

- gsn:

  Integer or NULL: a single number of grid points for all the searched
  parameters, a vector for the coefficients in the form of start, or a
  list with `fixef`, `VarCorr` and `sigma`, see Details. NA, or NULL
  (default), for 10 points. A parameter with 1 point stays at its "lm"
  starting value.

## Value

A named numeric vector of starting values, one for each model
coefficient. With method "grid" and variances of the random effects or
sigma in the grid, a start list for
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md):
the coefficients (`fixef`), the variances of the random effects
(`VarCorr`: the best ones of the grid, those of a start list, and NA for
the entries that gcTMB starts from the data) and `sigma`.

## Details

Method "lm" linearises the growth curve: for a given asymptote b1, the
mean response y at each time t is transformed to a straight line in t or
log(t): log(y/(b1 - y)) = (t - b2)/b3 for the logistic curve,
-log(-log(y/b1)) = (t - b2)/b3 for gompertz, qnorm(y/b1) = (t - b2)/b3
for normal, log(y/(b1 - y)) = b3 (log t - log b2) for hill, and
log(-log(1 - y/b1)) = b3 (log t - log b2) + log((b3 - 1)/b3) for
weibull. A linear regression of the transformed responses on t or log(t)
gives b2 and b3 from its intercept and slope, e.g. b3 as the inverse of
the slope and b2 as the time at which the line crosses zero for the
logistic model; with b2 or b3 given in `start`, only the other one is
estimated. The weibull shape b3 starts at least at 1.1. The observed
responses often do not reach the asymptote yet, so b1 is profiled: for
asymptotes from just above the largest mean response to four times it,
the linearised fit gives b2 and b3, b1 is refitted by least squares for
this curve, and the asymptote with the smallest residual sum of squares
is used. Mean responses below 1\\ linearised curve and are left out.
With covariates in `fform`, the pooled starting value of each parameter
is projected onto its design matrix, giving the intercept or each group
the pooled value and contrasts a value of zero. Then, for each parameter
with coefficients of covariates without a starting value in `start`
(NA), the starting values are computed in the same way within each
combination of the covariates of fform (each cell), and these
coefficients are the least squares fit of the cell values, on the scale
of the link, on the design, weighted by the numbers of observations of
the cells, with the given coefficients kept: e.g. the contrast of a
factor is the difference of the starting values of its levels.
Coefficients given in `start` are kept, so 0 for the contrasts gives the
pooled starting values. Cells with fewer than 5 distinct times are left
out, and with more than 50 cells the pooled starting values are kept.
The threshold b4, fixed at 0 by default, starts when estimated where the
curve without truncation reaches 1\\ time with a positive count, and for
the lognormal and beta families before all times, as positive responses
are impossible before the threshold. The asymmetry b5 starts at 1, the
symmetric curve, with which b2 and b3 are linearised unless b5 is given
in start; b4 without truncation starts at 0.

The beta, beta_capped, chapmanrichards and korf curves are not
linearised: b1-b3 are fitted by least squares to the mean responses
(above the intercept b4 of chapmanrichards and korf), with b4 at its
value in start, or by default 1.3 (chapmanrichards, korf) or 0 (beta).
For chapmanrichards and korf, the asymptote b1 is at most twice the
largest mean response, as pooled over groups the least squares may have
no finite asymptote. For chapmanrichards they start from the shape b3 =
3, for korf from the shape b3 = 2, with the rate or coefficient b2 that
puts the inflection point where the mean response is closest to the
fraction of the asymptote reached there.

Method "grid" evaluates the likelihood at all combinations of a grid of
parameter values and returns the best grid point. The grid is set up in
three steps:

1.  *Which parameters are searched.* A coefficient is searched if it is
    estimated (not fixed), has at least 2 grid points in `gsn`, and has
    a range: both bounds given in `gsl` and `gsu`, or a default range.
    Default ranges exist only for b2 (the time range extended by a
    quarter at both ends, positive with the log link) and b3 (1/4 to 4
    times its "lm" starting value, log-spaced; on the scale of its
    link), and only when the parameter has a single coefficient in
    `fform`; a bound given in `gsl` or `gsu` alone replaces that end of
    the default range. The asymptote b1, the other parameters and the
    coefficients of covariates are therefore only searched with both
    bounds. The variances of the random effects (component `VarCorr`)
    and the residual standard deviation or dispersion (`sigma`) have no
    default ranges and are only searched with both bounds.

2.  *The values of each searched parameter.* `gsn` points from the lower
    to the upper bound: evenly spaced for the coefficients (log-spaced
    for the default range of b3 with the identity link), evenly spaced
    on the log scale of the standard deviation for the variances, and on
    the log scale for sigma, so that the bounds of these must be
    positive.

3.  *The grid.* All combinations of these values, so that the number of
    evaluations is the product of the numbers of points of the searched
    parameters, e.g. 10 x 10 = 100 for the default grid of b2 and b3.
    The parameters that are not searched stay at their "lm" starting
    values (or the values given in `start`).

The grid is evaluated without random effects, unless it includes
variances of the random effects or sigma of a model with random effects
(`rform`): then each point is evaluated on the likelihood of that model,
with the random effects integrated out by the Laplace approximation,
which is much slower, as each point needs an inner optimisation. The
correlations of the random effects and the parameters of `correlation`
and `variance` of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md) are
not searched.

The arguments `gsl`, `gsu` and `gsn` take the forms of `start`: a
numeric vector for the coefficients, with one entry for each
coefficient, or named by parameter (e.g. `c(b2=20)` for all coefficients
of b2), or named by coefficient as the output of `gcTMBstart`, so that
`gsl=0.7*s` and `gsu=1.3*s` give a grid around the starting values `s`;
or a list with the components `fixef` (the coefficients, as such a
vector), `VarCorr` (the variances of the random effects: for each term,
named as by
[`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
a covariance matrix with NA off the diagonal, or a vector of the
variances; a single matrix or vector for one term) and `sigma`. NA, or a
component left out, means no bound (the default range of b2 and b3).
`gsn` is a single number of points for all the searched parameters, a
vector for the coefficients (the others get 10), or such a list, whose
`VarCorr` may also be a single number for all the variances; NA, or NULL
(default), gives 10 points. A parameter with 1 point is not searched.

## Examples

``` r
gcTMBstart(Height ~ DAS, data=FabaHeights25, model="gompertz")
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>      131.87454       27.92580       19.32536        0.00000        1.00000 
# with a given asymptote, from which b2 and b3 are linearised
gcTMBstart(Height ~ DAS, data=FabaHeights25, start=c(b1=120))
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>      120.00000       33.47664       11.57527        0.00000        1.00000 
# best point of a grid of b2 and b3 values: 10 x 10 points over the default ranges
gcTMBstart(Height ~ DAS, data=FabaHeights25, method="grid", gsn=c(1, 10, 10, 1, 1))
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>     118.820547      33.583333       9.643623       0.000000       1.000000 
# a grid of 5 x 5 points within 20\% of the "lm" starting values of b2 and b3
s <- gcTMBstart(Height ~ DAS, data=FabaHeights25)
gcTMBstart(Height ~ DAS, data=FabaHeights25, method="grid", gsl=0.8*s, gsu=1.2*s, gsn=c(b2=5, b3=5))
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>      116.18009       29.72306       12.37452        0.00000        1.00000 
# with a random asymptote of the plants: 5 variances of the asymptote from 1 to 100 and 5 values
# of sigma from 0.5 to 10, with b2 and b3 at their "lm" starting values (1 point for the
# coefficients), 25 points on the Laplace likelihood; the result is a start list
st <- gcTMBstart(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25, method="grid",
                 gsl=list(VarCorr=1, sigma=0.5), gsu=list(VarCorr=100, sigma=10),
                 gsn=list(fixef=1, VarCorr=5, sigma=5))
st
#> $fixef
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>      118.82055       33.02562       11.24957        0.00000        1.00000 
#> 
#> $VarCorr
#> $VarCorr$Plant_ID
#>      [,1]
#> [1,]  100
#> 
#> 
#> $sigma
#> [1] 4.728708
#> 
fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25, start=st)
```
