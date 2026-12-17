# Fit and compare several growth models

Fits the same data with several growth models, one call of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
each, and compares them by information criteria and goodness of fit (see
[`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)).
The fits are kept, so that each can be used as any other, e.g.
`fits[["gompertz"]]`.

## Usage

``` r
fitmodels(
  form,
  data,
  models = c("logistic", "gompertz", "hill", "weibull", "normal", "gamma"),
  fform = NULL,
  fix = NULL,
  link = NULL,
  start = NULL,
  ...,
  rank = "AIC",
  parallel = TRUE,
  progress = TRUE
)

# S3 method for class 'gcTMBmodels'
print(x, digits = 4, ...)

# S3 method for class 'gcTMBmodels'
x[i]
```

## Arguments

- form:

  Formula. The response and the time, as in
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- data:

  Data frame.

- models:

  Character vector. The growth models (see `model` of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)).
  The names of the vector, if given, are the labels of the fits,
  otherwise the models (made unique). By default the sigmoid curves:
  logistic, gompertz, hill, weibull, normal and gamma.

- fform, fix, link, start:

  The arguments of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md):
  the same for all models, or a list with an entry for each model, see
  Details.

- ...:

  Further arguments of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
  the same for all models. The fits do not show the progress messages of
  `verbose`, which would flood the console; the calls of the fits keep
  it, so that
  [`refit`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  of one of them shows them.

- rank:

  Character string. The criterion the models are ranked by, a column of
  [`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md),
  e.g. "AIC" (default), "BIC" or "CCC.m"; criteria where larger is
  better (R2, CCC) rank decreasing.

- parallel:

  Logical. If TRUE (default), fit the models in parallel, see Details;
  FALSE for one after another, also with a parallel plan set.

- progress:

  Logical. Show a progress bar over the fits.

- x:

  A gcTMBmodels object, the result of `fitmodels`.

- digits:

  Integer. Number of significant digits

- i:

  Indices or labels of the fits to keep.

## Value

A gcTMBmodels object: a named list of the fits (gcTMB objects, or the
error message of a fit that failed), with the attributes `criteria` (the
data frame of
[`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
of all the fits, with the column `converged`), `rank` and `specs` (how
each model was fitted) and `seconds` (the time of each fit).
`criteria(x)` gives the criteria of the fits again.

## Details

The arguments `fform`, `fix`, `link` and `start` are either the same for
all the models, as in
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md), or
given for each model: a list with one entry for each model, of the same
length as `models`, or named by the labels of the models (models left
out get the default, NULL). An entry is what `gcTMB` takes, NULL
included. Since a list of formulas is also the form of `fform` in
`gcTMB`, a list of formulas of the same length as `models` is read as
one entry for each model; to give the same list of formulas to all the
models, repeat it for each. The printed comparison lists how each model
was fitted, so that this can be checked. The other arguments of `gcTMB`
in `...`, e.g. `rform`, `family`, `correlation` or `control`, are the
same for all the models, except `correlation` given as a list with a
structure for each model (NULL for none), of the same length as `models`
or named by their labels: e.g. the same growth model with several
correlation structures, as
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
does for `corARMA` with several orders. Such a fit of ARMA(p, q), p and
q positive, whose autoregressive and moving average roots nearly cancel
is marked redundant and not ranked (see
[`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)).

The same model can be fitted several times with other arguments, under
other labels: e.g. the logistic curve with and without an estimated
asymmetry b5, the Richards curve, with
`models=c(logistic="logistic", richards="logistic")` and
`fix=list(richards=c(b5=FALSE))`, `link=list(richards=c(b5="log"))`. Any
model can estimate its asymmetry in the same way, and the threshold b4
(fixed at 0 by default) with `fix=c(b4=FALSE)`, e.g. to compare the
sigmoid curves with `"beta_capped"`, which estimates the start of growth
b4.

The fits run in parallel (`parallel=TRUE`, the default, with the package
future): with the plan of future set by the user (see
[gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)),
or otherwise in background R sessions that fitmodels starts and closes
itself, one for each model up to the number of cores less one
([`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html)).
Starting them takes a few seconds. The workers use the installed version
of gcTMB. With `parallel=FALSE`, or without this package, the fits run
one after another, without the offer to run them in parallel that
[gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)
describes. A fit that fails is kept as its error, and a fit that did not
converge (see
[`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md))
is kept, but not ranked. Since the models are not nested, they are
compared by the criteria, not by likelihood ratio tests.

## See also

[`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md),
[`plot.gcTMBmodels`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMBmodels.md)

## Examples

``` r
fits <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz", "weibull"))
#> 
[======>             ] 1/3  33%  0.08 s per fit  ~3 s left
[=============>      ] 2/3  67%  0.07 s per fit  <1 s left
[====================] 3/3 100%  0.06 s per fit           
fits
#> Comparison of 3 models (Height ~ DAS), ranked by AIC:
#> 
#>  model    df logLik    AIC deltaAIC    BIC  CCC.m  CCC.c RMSE.m RMSE.c
#>  logistic  4 -699.2 1406.5     0.00 1419.7 0.9687 0.9687 0.5446  7.982
#>  gompertz  4 -699.8 1407.7     1.19 1420.9 0.9686 0.9686 0.8224  8.006
#>  weibull   4 -699.9 1407.8     1.29 1421.0 0.9686 0.9686 0.8415  8.008
#>       ME.m      ME.c converged
#>  -0.006186 -0.006186       yes
#>    0.03618   0.03618       yes
#>    0.05968   0.05968       yes
#> 
#> Models:
#>   logistic  logistic
#>   gompertz  gompertz
#>   weibull   weibull
#> 
#> Selected by each criterion (converged fits): AIC logistic; AICsc logistic; BIC
#>   logistic; BICsc logistic; BICc logistic; CCC.m logistic; CCC.c logistic;
#>   RMSE.m logistic; RMSE.c logistic.
#> deltaAIC: the difference to the best model. CCC: concordance correlation,
#> RMSE: root mean squared error, ME: mean error; .m marginal (the mean
#> observation of each time against the population curves), .c conditional (the
#> observations against the fitted curves, with the random effects), see
#> ?criteria.

# the logistic curve with and without an estimated asymmetry b5 (the Richards curve)
fitr <- fitmodels(Height ~ DAS, data=FabaHeights25,
                  models=c(logistic="logistic", richards="logistic"),
                  fix=list(richards=c(b5=FALSE)), link=list(richards=c(b5="log")))
#> 
[==========>         ] 1/2  50%  0.25 s per fit  ~2 s left
[====================] 2/2 100%  0.26 s per fit           
plot(fits)


# the sigmoid curves with an estimated start of growth b4, beside beta_capped
fits4 <- fitmodels(Height ~ DAS, data=FabaHeights25,
                   models=c("logistic", "gompertz", "beta_capped"),
                   fix=list(c(b4=FALSE), c(b4=FALSE), NULL))
#> 
[======>             ] 1/3  33%  0.08 s per fit  ~16 s left
[=============>      ] 2/3  67%  0.08 s per fit  ~4 s left 
[====================] 3/3 100%  0.07 s per fit           
fits4
#> Comparison of 3 models (Height ~ DAS), ranked by AIC:
#> 
#>  model       df logLik    AIC deltaAIC    BIC  CCC.m  CCC.c RMSE.m RMSE.c
#>  beta_capped  4 -699.4 1406.8     0.00 1419.9 0.9687 0.9687 0.6217  7.988
#>  logistic     5 -699.2 1408.5     1.71 1425.0 0.9687 0.9687 0.5415  7.982
#>  gompertz     5 -699.7 1409.3     2.56 1425.8 0.9686 0.9686 0.7518  7.999
#>       ME.m      ME.c converged
#>    0.01753   0.01753       yes
#>  3.491e-11 3.491e-11       yes
#>    0.02259   0.02259       yes
#> 
#> Models:
#>   logistic     logistic; fix c(b4 = FALSE)
#>   gompertz     gompertz; fix c(b4 = FALSE)
#>   beta_capped  beta_capped
#> 
#> Selected by each criterion (converged fits): AIC beta_capped; AICsc
#>   beta_capped; BIC beta_capped; BICsc beta_capped; BICc beta_capped; CCC.m
#>   logistic; CCC.c logistic; RMSE.m logistic; RMSE.c logistic.
#> deltaAIC: the difference to the best model. CCC: concordance correlation,
#> RMSE: root mean squared error, ME: mean error; .m marginal (the mean
#> observation of each time against the population curves), .c conditional (the
#> observations against the fitted curves, with the random effects), see
#> ?criteria.
```
