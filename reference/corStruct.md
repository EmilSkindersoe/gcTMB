# Autocorrelation of the residuals within groups

Correlation structures for the residuals of the observations of a curve
over time (or in space), for the `correlation` argument of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
with the same arguments and the same parameterisation as `corAR1`,
`corCAR1`, `corExp`, `corGaus` and `corARMA` of the package nlme (whose
objects
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
also accepts).

## Usage

``` r
corAR1(value = 0, form = ~1, fixed = FALSE)

corCAR1(value = 0.2, form = ~1, fixed = FALSE)

corExp(
  value = numeric(0),
  form = ~1,
  nugget = FALSE,
  metric = c("euclidean", "maximum", "manhattan"),
  fixed = FALSE
)

corGaus(
  value = numeric(0),
  form = ~1,
  nugget = FALSE,
  metric = c("euclidean", "maximum", "manhattan"),
  fixed = FALSE
)

corARMA(value = double(p + q), form = ~1, p = 0, q = 0, fixed = FALSE)
```

## Arguments

- value:

  Numeric. The starting value of the parameters, or their values with
  `fixed=TRUE`: rho, between -1 and 1 (default 0) for `corAR1` and
  between 0 and 1 for `corCAR1`, by default the rho with a correlation
  of 0.2 at the median time d between successive observations of a
  group, \\0.2^{1/d}\\, so that the start does not depend on the unit of
  time (0.2 if `fixed=TRUE`, as in nlme); for `corExp` and `corGaus` the
  range, or with a nugget the range and the nugget (default: see
  Details); for `corARMA` the p autoregressive and then the q moving
  average coefficients (default all 0)

- form:

  One-sided formula. The time covariate (or the position variables,
  `~ x + y | group`, for `corExp` and `corGaus`) and the grouping
  factor, `~ time | group`. Without a grouping factor, the residuals of
  all observations form a single series when the model has no random
  effects, and are grouped by the innermost grouping factor of the
  random effects (the one with most levels) otherwise, as in
  [`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html). Without a time
  covariate (`~ 1` or `~ 1 | group`), the times are the positions of the
  observations within their group.

- fixed:

  Logical. If TRUE, the parameters are fixed at `value` and not
  estimated

- nugget:

  Logical. If TRUE, the spatial structure has a nugget

- metric:

  Character. The distance between positions of several variables:
  "euclidean" (default), "maximum" or "manhattan", as in
  [`dist`](https://rdrr.io/r/stats/dist.html); all give \|t - s\| for a
  single time covariate

- p, q:

  Non-negative integers. The orders of the autoregressive and the moving
  average parts of `corARMA`, as in nlme. Vectors give a grid:
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  then fits the model once for each combination of an order of `p` and
  one of `q` and compares the fits, see Details.

## Value

An object of class `c("corAR1", "corStruct")` or
`c("corCAR1", "corStruct")`: `value` on the unconstrained scale of nlme,
log((1 + rho)/(1 - rho)) for AR(1) and log(rho/(1 - rho)) for CAR(1),
with the attributes `formula` and `fixed`; or of class
`c("corExp", "corSpatial", "corStruct")` or
`c("corGaus", "corSpatial", "corStruct")`: `value` on the natural scale,
as in nlme, with the attributes `formula`, `nugget`, `metric` and
`fixed`; or of class `c("corARMA", "corStruct")`: `value` on the
unconstrained scale of nlme, with the attributes `formula`, `fixed`, `p`
and `q` (with several orders, `value` is empty).

## Details

The residuals of different groups are independent. Within a group, the
residuals e are stationary, with the residual variance sigma^2 of the
model (sigma^2/w for weights w). For `corAR1` and `corCAR1`, the
correlation is \$\$cor(e_s, e_t) = rho^{\|t - s\|},\$\$ with rho the
correlation of residuals one unit of time apart (Zuur et al., 2009,
Section 6.1; Pinheiro and Bates, 2000, Section 5.3):

- `corAR1`: the autoregressive process of order 1 at integer times
  (positions), with -1 \< rho \< 1; gaps in the times are allowed, e.g.
  measurements every second day with `form = ~ day | ID` and a day
  without measurement, with the correlation rho^2 across a gap of two
  days. Without a time covariate (`form = ~ 1 | ID`), the time is the
  position of the observation within its group, in the order of the
  data;

- `corCAR1`: the continuous-time autoregressive process of order 1, for
  times that need not be integers and unequally spaced observations,
  with 0 \< rho \< 1.

The times must be unique within a group. As the process is Markov, the
likelihood is the product of the density of the first residual of each
group and the conditional densities of each residual given the previous
one, normal with mean rho^dt e_prev and variance sigma^2 (1 - rho^(2
dt)) for the time dt between them, which is exact and linear in the
number of observations.

The spatial structures `corExp` and `corGaus` give the correlation as a
function of the distance d between the positions of two observations of
a group, with a range r \> 0 and, with `nugget=TRUE`, a nugget 0 \< n \<
1 (n = 0 otherwise):

- `corExp`: \\cor = (1 - n) \exp(-d/r)\\;

- `corGaus`: \\cor = (1 - n) \exp(-(d/r)^2)\\.

The position is the time covariate (`~ time | group`), with d the time
between the observations, or several covariates (`~ x + y | group`),
with d the distance of `metric`. Without a nugget, `corExp` in time is
`corCAR1` with rho = exp(-1/r). The nugget is the part of the residual
variance that is independent between observations, such as measurement
error, besides the correlated deviations of the process (Diggle, 1988);
with it, observations at the same position are allowed. The residuals of
a group are multivariate normal with this correlation matrix, so the
time of a fit grows with the cube of the number of observations per
group. As in nlme, the default starting value of the range is 90\\

`corARMA` is the autoregressive-moving average process of order (p, q)
at integer times (positions without a time covariate), as `corAR1`:
\$\$e_t = \phi_1 e\_{t-1} + \dots + \phi_p e\_{t-p} + a_t + \theta_1
a\_{t-1} + \dots + \theta_q a\_{t-q},\$\$ with a_t independent, for
correlations that AR(1) does not describe, e.g. negative at lag 2 or
falling slowly after a drop at lag 1 (Box and Jenkins). The coefficients
are those of a stationary and invertible process, kept so by the
parameterisation of nlme through partial autocorrelations (Jones 1980).
The residuals of a group are multivariate normal with the ARMA
autocorrelations of their lags, so gaps in the times are allowed, and
the time of a fit grows with the cube of the number of observations per
group. As the time is the index of the process, a lag of one is one unit
of the time covariate: for measurements every 7 days on a day scale,
ARMA(1, 0) is an AR(1) with rho^7 between successive measurements, and
positions (`~ 1 | group`) are often the better scale; for unequally
spaced times use `corCAR1`.
[`ACF`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md) shows
the autocorrelations and partial autocorrelations of the residuals,
which suggest the orders: the partial autocorrelations of AR(p) vanish
beyond lag p, the autocorrelations of MA(q) beyond lag q.

Vectors `p` and `q` give a grid of orders:
`gcTMB(..., correlation = corARMA(form = ~ 1 | Plant_ID, p = 0:2, q = 0:2))`
fits the model once for each combination, through
[`fitmodels`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md),
and returns their comparison (a `gcTMBmodels` object ranked by AIC, with
each fit in it, e.g. `fits[["ARMA(1, 1)"]]`). ARMA(0, 0) is the fit
without a correlation structure. Redundant parameterisations are left
out or not ranked: each combination is fitted once; orders with more
parameters than the largest lag within the groups (p + q greater than
it), whose coefficients the data cannot identify, are not fitted; and a
fit with p and q positive whose autoregressive and moving average
polynomials have a nearly common root (inverse roots less than 0.1
apart) is marked redundant and not ranked, as the common factor cancels
and ARMA(p - 1, q - 1), also in the grid when the grid has those orders,
gives about the same correlation with parameters that are identified.
**A grid is expensive**: each order is a complete fit, the dense
correlation matrices of the groups make each slower than a fit with
AR(1) or CAR(1), and the fits run in parallel only as far as `fitmodels`
does (one after another with `options(gcTMB.parallel = FALSE)`). **It is
also unstable on large models**: higher orders are often only weakly
identified, with flat or several optima in the coefficients, which the
random effects and the variance function can trade against; such fits
may not converge, or converge to a local optimum. Keep the grid small (p
and q up to 2 or 3), and choose among the orders with `ACF` first.

The estimated parameters are in `coef(fit)` as `cor_par:AR1` or
`cor_par:CAR1`, `cor_par:range` and `cor_par:nugget`, or `cor_par:Phi1`,
..., `cor_par:Theta1`, ... (the transformed partial autocorrelations of
ARMA, log((1 + r)/(1 - r)), which `confint` leaves on this scale, as the
coefficients depend on all of them together), on the unconstrained scale
of nlme (`coef` of an nlme `corStruct`): the logit link log(rho/(1 -
rho)) for CAR(1), and log((1 + rho)/(1 - rho)), the logit of (1 +
rho)/2, for AR(1), whose rho lies between -1 and 1; log(r) for the range
and log(n/(1 - n)) for the nugget. Wald intervals are computed on this
scale and transformed back.
[`corpars`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
gives rho (or the range and nugget), and
`confint(fit, parm="cor_par:CAR1")` an interval for rho. If nlme is
attached after gcTMB, its constructors mask these; gcTMB accepts their
objects, and gcTMB's correlation structures can be passed to
[`nlme::gls`](https://rdrr.io/pkg/nlme/man/gls.html),
[`nlme::gnls`](https://rdrr.io/pkg/nlme/man/gnls.html),
[`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html) and
[`nlme::nlme`](https://rdrr.io/pkg/nlme/man/nlme.html).

## References

Box, G.E.P., Jenkins, G.M., Reinsel, G.C. and Ljung, G.M. (2015). Time
Series Analysis: Forecasting and Control, 5th edition. Wiley, Hoboken.

Jones, R.H. (1980). Maximum likelihood fitting of ARMA models to time
series with missing observations. Technometrics 22, 389-395.

Diggle, P.J. (1988). An approach to the analysis of repeated
measurements. Biometrics 44, 959-971.

Pinheiro, J.C. and Bates, D.M. (2000). Mixed-Effects Models in S and
S-PLUS. Springer, New York.

Zuur, A.F., Ieno, E.N., Walker, N.J., Saveliev, A.A. and Smith, G.M.
(2009). Mixed Effects Models and Extensions in Ecology with R. Springer,
New York.

## See also

[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
[`corpars`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
for the estimate of rho, and `residuals(fit, type="normalized")` for
residuals that are independent under the model.

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25,
             correlation=corCAR1(form=~ DAS | Plant_ID))
corpars(fit)
#>       rho 
#> 0.9593854 
# spatial correlation between neighbouring trees of a plot, with a nugget (independent
# measurement error), on five of the plots
pines <- droplevels(subset(PineHeightDiameter, Plot %in% 1:5))
fitn <- gcTMB(Height ~ DBH, rform=b1 ~ 1 | Plot, data=pines, model="chapmanrichards",
              correlation=corExp(form=~ X + Y | Plot, nugget=TRUE))
corpars(fitn)
#>     range    nugget 
#> 8.4015792 0.2542912 
# ARMA(1, 1) in the positions of the observations within the plants, and a grid of orders
fita <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25,
              correlation=corARMA(form=~ 1 | Plant_ID, p=1, q=1))
corpars(fita)
#>      Phi1    Theta1 
#> 0.6321716 0.2475092 
# \donttest{
grid <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25,
              correlation=corARMA(form=~ 1 | Plant_ID, p=0:1, q=0:1))
#> 
[=====>              ] 1/4  25%  0.91 s per fit  ~6 s left
[==========>         ] 2/4  50%  0.78 s per fit  ~2 s left
[===============>    ] 3/4  75%  0.78 s per fit  ~1 s left
[====================] 4/4 100%  0.81 s per fit           
grid
#> Comparison of 4 models (Height ~ DAS), ranked by AIC:
#> 
#>  model        df logLik    AIC deltaAIC    BIC  CCC.m  CCC.c RMSE.m RMSE.c
#>  ARMA(1, 1)   17 -480.1  994.3     0.00 1050.3 0.9718 0.9972  1.415  2.433
#>  ARMA(1, 0)   16 -482.3  996.5     2.27 1049.3 0.9718 0.9974  1.379  2.345
#>  ARMA(0, 1)   16 -485.1 1002.1     7.86 1054.9  0.972 0.9982  1.334   1.95
#>  uncorrelated 15 -508.2 1046.3    52.09 1095.8  0.972 0.9984  1.301  1.828
#>      ME.m       ME.c converged
#>     0.083   -0.02054       yes
#>   0.08801 -0.0005092       yes
#>  0.009766   -0.05496       yes
#>   0.03299   -0.00986       yes
#> 
#> Models:
#>   uncorrelated  logistic; fform b1 + b2 ~ trt
#>   ARMA(1, 0)    logistic; fform b1 + b2 ~ trt; correlation corARMA(form = ~1 |
#>                 Plant_ID, p = 1, q = 0)
#>   ARMA(0, 1)    logistic; fform b1 + b2 ~ trt; correlation corARMA(form = ~1 |
#>                 Plant_ID, p = 0, q = 1)
#>   ARMA(1, 1)    logistic; fform b1 + b2 ~ trt; correlation corARMA(form = ~1 |
#>                 Plant_ID, p = 1, q = 1)
#> 
#> Selected by each criterion (converged fits): AIC ARMA(1, 1); AICsc ARMA(1, 1);
#>   BIC ARMA(1, 0); BICsc ARMA(1, 0); BICc ARMA(1, 0); CCC.m uncorrelated; CCC.c
#>   uncorrelated; RMSE.m uncorrelated; RMSE.c uncorrelated.
#> deltaAIC: the difference to the best model. CCC: concordance correlation,
#> RMSE: root mean squared error, ME: mean error; .m marginal (the mean
#> observation of each time against the population curves), .c conditional (the
#> observations against the fitted curves, with the random effects), see
#> ?criteria.
# }
```
