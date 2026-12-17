# Set the covariance of the estimates of a fit

Returns the fit with another covariance matrix of its estimated
parameters: the sandwich (cluster-robust) covariance, or back the
model-based covariance (the inverse Hessian). All Wald standard errors,
tests and intervals of the returned fit then use it:
[`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md),
`vcov`,
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
[`confint.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
(Wald intervals),
[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
(standard errors and confidence intervals),
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).
The likelihood, and everything computed from it, are unchanged: the
estimates, `logLik`,
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md),
profile intervals, the prediction intervals of new observations,
`simulate` and
[`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md).

## Usage

``` r
setvcov(
  object,
  type = c("sandwich", "model"),
  cluster = NULL,
  adjust = c("HC1", "HC0")
)
```

## Arguments

- object:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- type:

  Character string. "sandwich" (default) for the sandwich covariance,
  "model" for the model-based covariance, the inverse Hessian.

- cluster:

  The clusters for type="sandwich": a one-sided formula, e.g.
  `~ Plot_ID`, evaluated in the data of the fit, or a vector with an
  entry for each observation of the fit (the rows of the data without
  missing values). NULL (default) for the default clusters, see Details.

- adjust:

  Character string. The small-sample adjustment for type="sandwich":
  "HC1" (default) or "HC0" (none), see Details.

## Value

The gcTMB object with the covariance of its estimates replaced. Its
component `vcovinfo` describes the sandwich covariance (NULL for the
model-based covariance), with the matrix of scores, a row for each
cluster and a column for each estimated parameter, as `scores`.

## Details

The sandwich covariance V M V has the inverse Hessian V of the fit as
bread and, as meat M, the sum over independent clusters of the outer
products of their scores, the gradients of their contributions to the
log-likelihood at the estimates. It is a different estimate of the same
covariance, not a better one: it remains approximately valid when the
variance function or the correlation within the clusters is
misspecified, as long as the mean curve is right and the clusters are
independent, but it is more variable than the model-based covariance,
and too small with few clusters. With fewer than about 30-50 clusters it
should be read with caution even with the small-sample adjustment. The
fixed effects of a model with random effects are the curve of a typical
individual; a misspecified random effect distribution can change these
estimates themselves, which the sandwich covariance does not correct.

The clusters must contain whole groups of every random effect term and
whole series of the correlation structure, which makes them independent
under the model. By default the clusters are the groups of the random
effect term (or the series of the correlation structure) that all others
are nested in, e.g. the plots for random effects of plants within plots;
without random effects and correlation structure each observation is a
cluster, which gives a covariance robust to a misspecified variance
function only (heteroscedasticity-consistent). Without random effects,
the scores of the observations are the gradients of their contributions
to the log-likelihood, by automatic differentiation, summed within the
clusters. With random effects, the score of a cluster is the gradient of
the Laplace approximation of its marginal log-likelihood, the likelihood
of the fit with the observations of all other clusters left out (the
random effects of their groups only have their normal density, which
integrates to one); this needs one Laplace approximation for each
cluster, of the observations of the cluster only.

The bread is the inverse of the observed Hessian, as for all families
and for random effects; for gaussian fits
[`sandwich::vcovCL`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html)
of the corresponding `nls` fit uses the Gauss-Newton approximation of
the Hessian instead, which gives slightly different standard errors with
the same scores.

With adjust="HC1" (default) the covariance is multiplied by G/(G - 1)
(n - 1)/(n - p) for G clusters, n observations with positive weights and
p estimated parameters, as type="HC1" of
[`sandwich::vcovCL`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html);
"HC0" has no adjustment. The tests and intervals of a fit with the
sandwich covariance are z tests and normal intervals, also for gaussian
models without random effects that otherwise use t quantiles
([`df.residual.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
is unchanged). The covariance includes all estimated parameters, also
the variance parameters, as `vcov`.

The fit with the sandwich covariance prints the covariance, the clusters
and their number in `summary`; `setvcov(fit, "model")` gives the fit
with the model-based covariance back.
[`update.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/update.gcTMB.md)
and [`refit`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
return fits with the model-based covariance.

## References

Zeileis, A., Koell, S. and Graham, N. (2020). Various versatile
variances: an object-oriented implementation of clustered covariances in
R. Journal of Statistical Software 95(1), 1-36.

## Examples

``` r
fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
# each observation a cluster: robust to a misspecified variance function
fs <- setvcov(fit)
summary(fs)
#> Call:
#> gcTMB(form = Height ~ DAS, data = FabaHeights25)
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 200
#> Log-likelihood: -699.2 (df = 4), AIC: 1406, BIC: 1420
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept) 120.7851     4.1820   28.88   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  30.7300     0.7726   39.77   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  12.8808     0.9240   13.94   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> Covariance of the estimates: sandwich (HC1), clusters: the observations (200); z tests and normal intervals.
#> 
#> Residual standard deviation: 8.043 on 197 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 3.4e-08
cbind(model=sqrt(diag(vcov(fit))), sandwich=sqrt(diag(vcov(fs))))
#>                    model   sandwich
#> b1:(Intercept) 3.6524219 4.18196827
#> b2:(Intercept) 0.6821992 0.77259783
#> b3:(Intercept) 0.9769467 0.92400229
#> log_sigma      0.0500000 0.06826051
# clustered by plant: also robust to correlation within the plants
summary(setvcov(fit, cluster=~ Plant_ID))
#> Call:
#> gcTMB(form = Height ~ DAS, data = FabaHeights25)
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 200
#> Log-likelihood: -699.2 (df = 4), AIC: 1406, BIC: 1420
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept) 120.7851     3.0715   39.32   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  30.7300     0.6064   50.68   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  12.8808     0.4794   26.87   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> Covariance of the estimates: sandwich (HC1), clusters: Plant_ID (25); z tests and normal intervals.
#> 
#> Residual standard deviation: 8.043 on 197 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 3.4e-08
# \donttest{
# random effects of the plants: the plants are the default clusters
fr <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
frs <- setvcov(fr)
summary(frs)
#> Call:
#> gcTMB(form = Height ~ DAS, rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights25)
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 200, groups: Plant_ID 25
#> Log-likelihood: -513.7 (df = 7), AIC: 1041, BIC: 1064
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept) 121.0884     3.1246   38.75   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  30.8663     0.6268   49.24   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  12.8415     0.4951   25.94   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> Covariance of the estimates: sandwich (HC1), clusters: Plant_ID (25); z tests and normal intervals.
#> 
#> Random effects:
#>  Groups   Name Std.Dev. Corr 
#>  Plant_ID b1   10.24         
#>           b2   2.56     -0.12
#> 
#> Residual standard deviation: 2.074
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 8.4e-05
timeto(frs, 50)
#> Times to reach the percentages of the asymptote:
#> 
#>  50%    SE
#>   33 0.719
#> 
#> Population curves of the covariates: the standard errors are the precision of
#> the estimates.
# }
```
