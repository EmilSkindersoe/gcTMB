# gcTMB Methods

**Colours of the printed summary:** `options(gcTMB.colour = FALSE)`
turns them off (`TRUE` turns them on), as does the environment variable
`NO_COLOR`. In a console that shows colours (a terminal, RStudio or
Positron), the coefficient table of
[`summary()`](https://rdrr.io/r/base/summary.html) prints intercepts in
yellow, contrasts in cyan and interactions in magenta, the colours of
the progress of `verbose`
([`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)),
which the same option turns off; the shades are those of the theme of
the console. Lines separate the coefficients of the parameters b1, b2,
..., with or without colours.

Methods for gcTMB fits: print, summary, coef, vcov, logLik, nobs,
df.residual, fitted, residuals, predict and simulate.

## Usage

``` r
# S3 method for class 'gcTMB'
print(x, digits = max(3L, getOption("digits") - 3L), n = NULL, ...)

# S3 method for class 'gcTMB'
summary(object, ...)

# S3 method for class 'summary.gcTMB'
print(x, digits = max(3L, getOption("digits") - 3L), n = NULL, ...)

# S3 method for class 'gcTMB'
logLik(object, ...)

# S3 method for class 'gcTMB'
nobs(object, ...)

# S3 method for class 'gcTMB'
df.residual(object, ...)

# S3 method for class 'gcTMB'
fitted(object, random = TRUE, ...)

# S3 method for class 'gcTMB'
residuals(
  object,
  type = c("pearson", "response", "quantile", "normalized"),
  random = TRUE,
  ...
)

# S3 method for class 'gcTMB'
predict(
  object,
  newdata = NULL,
  random = TRUE,
  se.fit = FALSE,
  interval = c("none", "confidence", "prediction"),
  level = 0.95,
  boot = NULL,
  nsim = 1000,
  seed = NULL,
  type = c("response", "parameters"),
  scale = c("original", "link"),
  deriv = 0,
  ...
)

# S3 method for class 'gcTMB'
coef(object, ...)

# S3 method for class 'gcTMB'
vcov(object, ...)

# S3 method for class 'gcTMB'
simulate(
  object,
  nsim = 1,
  seed = NULL,
  re = c("new", "fitted", "none"),
  newdata = NULL,
  ...
)
```

## Arguments

- x, object:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- digits:

  Integer. Number of significant digits in the printed output

- n:

  Integer or NULL. The maximum number of coefficients printed; NULL
  (default) for the option `gcTMB.print.max`, 100 unless set, e.g.
  `options(gcTMB.print.max = 200)`; `Inf` for all. When coefficients are
  left out, a note at the end says how many, and how to show or extract
  all of them

- ...:

  Not used; the methods other than print (and nobs) warn about arguments
  given here, e.g. an argument of gcTMB() by a misplaced parenthesis.

- random:

  Logical, or the names of grouping factors of the random effects. If
  TRUE, the random effects are included in the predictions, fitted
  values and residuals (conditional residuals). TRUE corresponds to the
  innermost level of `predict` and `fitted` of nlme, and FALSE to
  `level=0` (`re.form=NA` of lme4). With the names of grouping factors,
  only the random effect terms whose grouping factors are all among them
  are included, as the intermediate levels of nlme: for plants nested in
  plots (`rform=b1 ~ 1 | Plot_ID/Plant_ID`), `random="Plot_ID"` gives
  the curves of the plots and `random=c("Plot_ID", "Plant_ID")` (the
  same as TRUE here) the curves of the plants; for crossed factors, e.g.
  plants and years, `random="Plant_ID"` gives the curves of the plants
  without the effects of the years. The other terms count as new groups
  for intervals. Not an argument of simulate, see re. For prediction
  intervals, random=TRUE gives the interval of a new observation in the
  group of each row of newdata, and random=FALSE the interval of a new
  observation in a new group, including the variance of the random
  effects. Rows of newdata with a level that is not in the fitted data
  are treated as new groups for that random effect term.

- type:

  Character string. For residuals, the type of residuals: "pearson"
  (default), the response residuals divided by the standard deviation of
  the fitted distribution and multiplied by the square root of the
  weights; "response", the observed minus the fitted values, as
  proportions for a binomial response; or "quantile", randomised
  quantile residuals (Dunn and Smyth, 1996), which are standard normal
  under the model. The types "response", "pearson" and "normalized" are
  those of `residuals` of nlme. "normalized" (gaussian and lognormal)
  are the standardised residuals decorrelated by the autocorrelation of
  the fit (see
  [`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)):
  each standardised residual minus rho^dt times the previous one of its
  group, divided by sqrt(1 - rho^(2 dt)), independent standard normal
  under the model, as in nlme; without autocorrelation they are the
  pearson residuals; for the other families they are the pearson
  residuals, with a warning. For the gaussian family, the quantile
  residuals are multiplied by the square root of the weights, as
  precision weights with standard deviation sigma/sqrt(w); for the other
  families they do not use the weights, as a weighted log-likelihood is
  not the density of a distribution of the observation. The quantile
  residuals are random for the count families; use set.seed for
  reproducible values. For the lognormal family, the pearson and
  quantile residuals are the standardised residuals of log(y), (log(y) -
  log(f))/sigma, multiplied by the square root of the weights. For
  predict, the type of prediction: "response" (default), the mean
  response at the times of newdata, or "parameters", the parameters
  among b1-b5 that the model uses, of the curve of each row of newdata,
  with a column asymptote for b1type="rate" (with its covariates in
  fform and, with random=TRUE, the random effects of its groups);
  newdata then needs no time. The standard errors of the parameters are
  those of the estimates, by the delta method, and their confidence
  intervals are computed on the scale of the link and back-transformed;
  with random=TRUE, they include the uncertainty of the predicted random
  effects of the fitted groups. Prediction intervals of the parameters
  add the variance of the random effects of the terms without a fitted
  level, the parameters of a new group, and are not available with boot.

- newdata:

  Data frame or NULL. The data for the predictions, with the time and
  the covariates of the model. If NULL, the original data is used. For
  simulate, the times, covariates and grouping variables of the
  observations to simulate, e.g. new times or new individuals; each
  level of a grouping variable is one curve, with random effects shared
  by its rows. With re = "new" all levels get new random effects; with
  re = "fitted" the levels in the fitted data keep their fitted random
  effects and the other levels get new ones; with re = "none" there are
  no random effects. For binomial responses the number of trials is
  taken from the response in newdata (one for a binary response).

- se.fit:

  Logical. If TRUE, predict returns the standard errors of the predicted
  means, by the delta method; with random=TRUE they include the
  uncertainty of the predicted random effects.

- interval:

  Character string. The type of interval of predict: "none",
  "confidence" for confidence intervals of the mean, computed on the log
  scale for poisson and lognormal and on the logit scale for binomial
  and beta responses, or "prediction" for prediction intervals of a new
  observation with weight 1. Gaussian and lognormal models without
  random effects use t quantiles with n - p degrees of freedom and the
  unbiased residual variance, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).
  For the gaussian and lognormal (on the log scale) families without
  boot, the prediction intervals use the normal (or t) distribution, and
  the variance of the random effects of new groups is added by the delta
  method. Otherwise they are quantiles of new observations simulated at
  nsim draws from the normal approximation of the fixed and random
  effects, with the variance parameters kept at their estimates, or at
  the bootstrap fits (see boot); with new random effects for new groups;
  for a binomial response as proportions, with the number of trials from
  the response in newdata (one for a binary response).

- level:

  Numeric between 0 and 1. Confidence level of the intervals of predict

- boot:

  A bootstrap.gcTMB object or NULL. A bootstrap sample of the model from
  [`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md).
  With NULL (default), the standard errors and confidence intervals use
  the delta method. With a bootstrap sample, predict gives the standard
  deviation of the bootstrap predictions as se.fit, percentile
  confidence intervals, and prediction intervals simulated at the
  bootstrap fits, including their variance parameters. The bootstrap
  responses have new random effects, so for random=TRUE the random
  effects of the fitted groups are drawn, for each bootstrap fit, from
  the Laplace approximation of their conditional distribution given the
  original data at the parameters of that fit.

- nsim:

  Integer. Number of response vectors to simulate; for predict, the
  number of parameter draws for simulated prediction intervals

- seed:

  Integer or NULL. Seed for the random number generator; NULL (default)
  sets no seed: the draws continue from the current state of the random
  number generator

- scale:

  Character string. For type="parameters", the scale of the parameters:
  "original" (default) or "link", the scale of the coefficients, see the
  argument link of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- deriv:

  Integer, 0 (default), 1 or 2. For predict with type="response": 0 for
  the curves, 1 for their growth rates, the derivative of the mean in
  time (e.g. cm per day), or 2 for the derivative of the growth rate
  (the acceleration of the growth). The derivatives are computed exactly
  by automatic differentiation of the curve in the TMB template, at the
  times of newdata, for the population curves (random=FALSE) or the
  curves of the fitted groups (random=TRUE, with the uncertainty of
  their predicted random effects in the standard errors). se.fit and
  interval="confidence" give their standard errors and Wald confidence
  intervals by the delta method on the scale of the rate, without the
  transformation of the intervals of the curves, as a rate can be
  negative; with boot, the standard deviations and percentile intervals
  at the bootstrap fits. interval="prediction" gives an error, as new
  observations have no growth rate. A truncated curve has a kink at its
  start b4, where the growth rate jumps from zero.

- re:

  Character string. The random effects of simulate: "new" (default)
  draws new random effects for each simulation, i.e. new individuals;
  "fitted" keeps the fitted (predicted) random effects, i.e. new
  observations of the same individuals, as `fitted(random=TRUE)`; "none"
  simulates around the population curve without random effects, as
  `fitted(random=FALSE)`. With newdata, "fitted" keeps the fitted random
  effects of the levels in the fit and draws new ones for the other
  levels.

## Value

Estimated model coefficients, variance-covariance matrix, or
predictions. predict returns a vector of predicted means, or, with
se.fit=TRUE or an interval, a data frame with the predicted means (fit),
their standard errors (se.fit), and the limits of the intervals (lwr,
upr). With type="parameters", it returns a matrix of the parameters used
by the model, a row for each row of newdata, or, with se.fit=TRUE or an
interval, a data frame with the row of newdata (row), the parameter, and
fit, se.fit, lwr and upr. coef and vcov include the variance parameters
(unlike `coef` of nlme and lme4, coef does not return the coefficients
of each group; see `predict(type="parameters")`): for each random effect
term the log standard deviations (log_sd:b1\|group, or
log_sd:b1:x\|group for a random slope of b1 in x) and, for correlated
random effects, the parameters of the correlation matrix
(corr_par:b2,b1\|group, unconstrained elements of the lower triangle of
its Cholesky factor, by row); and the log residual standard deviation
(log_sigma, gaussian; of log(y) for lognormal), log precision (log_phi,
beta), log size (log_theta, nbinom2), log dispersion (log_phi, nbinom1)
or log precision (log_phi, betabinomial); and for an estimated
autocorrelation the parameter cor_par:AR1 or cor_par:CAR1, or
cor_par:range and cor_par:nugget, on the unconstrained scale of nlme
(`coef` of an nlme corStruct), see
[`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md).
summary returns a summary.gcTMB object with the coefficient table
(Estimate, Std. Error, and the Wald test of a coefficient of zero: the z
value and its p-value, or the t value with small-sample inference, see
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)),
`coeftype`, the kind of each coefficient ("intercept", "contrast" for
main effects, i.e. contrasts of factors and slopes of covariates, or
"interaction"; the levels of the first factor of a formula without an
intercept, e.g. `b1 ~ 0 + Genotype`, are intercepts), the variance
components, log-likelihood, AIC and BIC, sample sizes and convergence
information. `smallsample` notes asymptotic tests with few data (printed
below the coefficients when there are covariates): random effects with
fewer than 10 groups, or, without random effects and without t tests,
fewer than 10 observations per parameter, for which the parametric
bootstrap is more reliable. If the Hessian of the parameters is not
positive definite, or passed as positive definite but is nearly singular
(`nearsingular`; rounding can make a singular Hessian pass, depending on
the platform), `flatdirs` holds the directions in which the likelihood
is flat or not at a maximum: the eigenvectors of the Hessian (scaled to
a unit diagonal) with an eigenvalue below 1e-6, each with its
`eigenvalue` and the `loadings` of the parameters of at least 0.2 in
absolute value. Changing these parameters together in the proportions of
the loadings hardly changes the likelihood, so the data cannot separate
them, e.g. two identical covariates, or a parameter of the random
effects that the data do not determine; the printed summary lists them.
When the optimiser ends with singular convergence (7) or false
convergence (8) but the Hessian passed, `weakdir` holds its weakest
direction (smallest eigenvalue), the likeliest cause of the message; and
`boundcor` names the correlations of the random effects close to -1 or 1
(beyond 0.99 in absolute value), which the data cannot estimate. Each
warning of the printed summary comes with a suggested fix, as do the
warnings of the fit and the red lines of its progress (`verbose`). The
printed coefficient table has a line between the coefficients of
different parameters (b1, b2, ...), and, in a console that shows colours
(a terminal, RStudio or Positron), colours the rows by `coeftype` in the
colours of the progress of `verbose`
([`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)),
whose shades the theme of the console sets: yellow for intercepts, cyan
for contrasts and magenta for interactions. The colours are left out in
knitr documents,
[`capture.output()`](https://rdrr.io/r/utils/capture.output.html) and
with the environment variable `NO_COLOR`;
`options(gcTMB.colour = FALSE)` turns them off, as for `verbose`, and
`TRUE` on. The examples on the pkgdown website show them, as pkgdown
turns the colours into HTML. The parameters are named as in
[`profile.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md):
on the link scale, `log_sd:` and `corr_par:` for the random effects.
Whether the family suits the data, e.g. overdispersion of counts, is
assessed with the quantile residuals (`residuals(fit, type="quantile")`
and
[`plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)),
which are standard normal under the model for every family. The p-values
of the coefficient table are not adjusted for the number of tests. With
treatment contrasts in fform, the coefficients of a parameter are the
differences of the levels to the reference level; the tests of the
differences between curves adjusted for their number are done by
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
(by default each level against a reference, by Dunnett's method), and
the test that a parameter is the same for all curves by
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md).
logLik returns the log-likelihood at the estimates, with the number of
free coefficients and variance parameters as degrees of freedom; it is
the maximum likelihood, comparable with nlme fits with `method="ML"`,
not with the REML fits of
[`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html) and
[`nlme::gls`](https://rdrr.io/pkg/nlme/man/gls.html). df.residual
returns the residual degrees of freedom n - p of gaussian and lognormal
models without random effects (small-sample inference, see
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)),
and Inf otherwise, where the tests and intervals are asymptotic (z
instead of t); as the `df` argument of
[`multcomp::glht`](https://rdrr.io/pkg/multcomp/man/glht.html) for the
times of
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
it gives multivariate t quantiles, or normal quantiles for Inf. simulate
returns a data frame with nsim columns of simulated responses at the
estimated parameters (or those set by
[`update.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/update.gcTMB.md)),
a row for each observation of the fit or row of newdata; for a binomial
response given as cbind(successes, failures), the number of successes.
Its attribute `ranef` has the random effects of each simulation, a list
named like the columns with an element in the format of
[`ranef`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
(for re = "fitted", the fitted random effects of the fitted levels; for
re = "none", zero), and its attribute `mean` the true means of the
simulated responses, a data frame like the simulations: the curve f(t)
of each observation with its random effects (the median for lognormal;
for binomial and beta-binomial responses the proportion).

## Examples

``` r
fit <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
summary(fit)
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
#> b1:(Intercept) 121.0884     2.2574   53.64   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  30.8663     0.5424   56.91   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  12.8415     0.2496   51.44   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Random effects:
#>  Groups   Name Std.Dev. Corr 
#>  Plant_ID b1   10.24         
#>           b2   2.56     -0.12
#> 
#> Residual standard deviation: 2.074
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 8.4e-05
coef(fit)
#>          b1:(Intercept)          b2:(Intercept)          b3:(Intercept) 
#>             121.0884446              30.8662604              12.8414641 
#>      log_sd:b1|Plant_ID      log_sd:b2|Plant_ID corr_par:b2,b1|Plant_ID 
#>               2.3259984               0.9403950              -0.1214161 
#>               log_sigma 
#>               0.7294995 
logLik(fit)
#> 'log Lik.' -513.6748 (df=7)
# the population curve with confidence and prediction intervals
nd <- data.frame(DAS=c(20, 40, 60))
predict(fit, newdata=nd, random=FALSE, interval="confidence")
#>         fit   se.fit       lwr       upr
#> 1  28.69590 1.021166  26.69445  30.69735
#> 2  77.60741 1.772894  74.13260  81.08221
#> 3 108.71077 1.958312 104.87254 112.54899
predict(fit, newdata=nd, random=FALSE, interval="prediction")
#>         fit   se.fit      lwr       upr
#> 1  28.69590 1.021166 18.03090  39.36089
#> 2  77.60741 1.772894 59.58726  95.62755
#> 3 108.71077 1.958312 88.99044 128.43109
# the curve of plant 6, and its parameters
predict(fit, newdata=data.frame(DAS=c(20, 40, 60), Plant_ID=6))
#> [1]  29.42109  81.76640 116.58430
predict(fit, newdata=data.frame(Plant_ID=6), type="parameters")
#>           b1       b2       b3
#> [1,] 130.789 31.81211 12.84146
head(residuals(fit, type="quantile"))
#> [1]  0.7935475  1.1835400  0.7464733  0.3406020 -0.7506480  0.8659088
dim(simulate(fit, nsim=5, seed=1))
#> [1] 200   5
# three new plants at new times
nd <- expand.grid(DAS=seq(10, 80, 10), Plant_ID=c("new1", "new2", "new3"))
sims <- simulate(fit, nsim=2, seed=1, newdata=nd)
head(sims)
#>       sim_1     sim_2
#> 1  15.84609  8.366161
#> 2  39.14342 24.477550
#> 3  66.27427 47.961726
#> 4  89.36434 69.243148
#> 5 110.53706 84.621353
#> 6 118.26703 95.285112
# the simulated random effects of the first simulation, and the true curves
attr(sims, "ranef")$sim_1
#> $Plant_ID
#>             b1         b2
#> new1  6.282544 -4.2577268
#> new2 -1.906770 -0.7764702
#> new3  8.620931  1.8089401
#> 
head(attr(sims, "mean"))
#>       sim_1     sim_2
#> 1  14.83514  9.183935
#> 2  37.61210 24.600568
#> 3  65.08007 45.680227
#> 4  89.99773 67.660289
#> 5 107.40156 84.962581
#> 6 117.45848 95.810595
```
