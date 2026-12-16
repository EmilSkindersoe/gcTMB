# Drop single fixed-effect terms from a gcTMB model

For each term of the fixed effects (`fform`) that can be removed,
`drop1` fits the model again without it and compares the refit with the
full model, by a likelihood ratio test and by the information criteria
AIC, BIC and BICc, as [`drop1`](https://rdrr.io/r/stats/add1.html) does
for linear models. It is the first step of simplifying a model of a
factorial design, e.g. `fform = b1 + b2 ~ Genotype*Treatment*Soil`: the
term with the largest p-value, or whose removal lowers the chosen
criterion the most, is dropped, and `drop1` is called again on the
smaller model.

## Usage

``` r
# S3 method for class 'gcTMB'
drop1(
  object,
  scope,
  test = c("LR", "boot"),
  nsim = 1000,
  seed = NULL,
  progress = TRUE,
  ncores = NULL,
  ...
)
```

## Arguments

- object:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- scope:

  Character vector or missing. The terms to try, by their row names
  (e.g. `"b1: Treatment"`) or by their labels (e.g. `"Treatment"`, for
  every parameter that has it); missing (default) for all terms that can
  be removed. A term contained in another term of its parameter cannot
  be given.

- test:

  Character string. "LR" (default) for likelihood ratio tests, or "boot"
  for parametric bootstrap likelihood ratio tests in addition. "Chisq"
  is accepted for "LR".

- nsim:

  Integer. Number of simulations of each test for `test = "boot"`.

- seed:

  Integer or NULL. Seed for the random number generator, for
  `test = "boot"`; NULL (default) sets no seed.

- progress:

  Logical. Show a progress bar for the refits and the bootstrap fits.

- ncores:

  Whole number or NULL. The number of background workers for the refits
  and the bootstrap fits: 1 runs them one after another without asking,
  NULL (default) leaves it to the plan of future, the option
  `gcTMB.parallel` or the question; see
  [gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md).

- ...:

  Not used.

## Value

A data frame of class `gcTMBdrop1` (and `anova`) with a row for the full
model (`<none>`) and one for each dropped term: the number of
coefficients removed (Df), the log-likelihood (logLik), AIC, BIC and
BICc, the likelihood ratio statistic (LR) and its p-value (Pr(\>LR)),
for `test = "boot"` the bootstrap p-value (Pr(boot)), and `converged`
(`"yes"` or `"no"`). The attribute `"fits"` holds the refits, named by
the rows, e.g. to continue with the smaller model; `"reasons"` the
reasons of the fits that did not converge; for `test = "boot"`, `"boot"`
the simulated likelihood ratio statistics of each term; `"fforms"` the
`fform` of each refit in short, as text. With no term to drop, only the
row `<none>`.

## Details

The terms follow the principle of marginality, as for `drop1` of linear
models: a term can be removed only if it is contained in no other term
of the same parameter. `Genotype*Treatment*Soil` offers only the
three-way interaction, `Genotype*Soil + Treatment` offers
`Genotype:Soil` and `Treatment`, and the main effects of `Genotype` and
`Soil` only once their interaction is gone. Each parameter b1-b5 is
handled separately: a formula shared by several parameters, e.g.
`b1 + b2 ~ Genotype*Treatment`, is split per parameter, so that a term
can be dropped from b1 while it stays on b2. The rows are named by the
parameter and the term, e.g. `"b1: Genotype:Treatment"`. Removing the
last term of a parameter leaves its intercept, also for a formula
without intercept (`~ Genotype - 1`, one coefficient per genotype,
becomes `~ 1`). Parameters whose coefficients are all fixed (e.g. b4 and
b5 by default) offer no terms. Only fixed effects are dropped, not
random effects (whose tests are on the boundary of the parameter space).

Each refit is
[`refit`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)`(object, fform = ..., startfrom = "fit")`:
it starts from the estimates of `object`, the coefficients of the
dropped term left out, and reuses all the other arguments of the fit,
except `verbose`: the refits do not show its progress messages. The
refits run in parallel after `future::plan(future::multisession)`, see
[gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md),
with a progress bar for `progress = TRUE`.

The table needs only the log-likelihoods of the refits, not their
standard errors. To speed it up, fit `object` with
`control = list(sdreport = FALSE)` (see
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)):
the refits inherit it and skip the covariance matrix of the estimates,
which saves about a quarter of the time of each fit with random effects.
The cost is a weaker check of the refits:
[`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
cannot check that the Hessian is positive definite, so a refit at a flat
or non-identifiable optimum may be marked as converged. The tests and
criteria themselves are the same.

The likelihood ratio statistic LR is twice the difference of the
log-likelihoods of the full model and the refit, with the number of
coefficients removed as degrees of freedom (Df), as
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
of the two fits gives. BICc (see
[`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md))
penalises the coefficients of covariates that are constant within the
groups of the random effects (e.g. the treatment of a plant) by the
logarithm of the number of groups instead of the number of observations,
so for the fixed effects of a design with repeated measurements it is
the criterion that counts the experimental units; without random effects
it is BIC. The column `converged` is `"no"` for a fit that fails
[`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
(the full model, row `<none>`, included): its log-likelihood may not be
the maximum, and its test and criteria are not reliable. The reasons are
in the attribute `"reasons"`.

Under the table, the printout gives the `fform` of each smaller model,
in short: the terms contained in no other term, written with `*`, e.g.
`b1 ~ Genotype*Treatment + Genotype*Soil + Treatment*Soil` for the model
without `Genotype:Treatment:Soil`. It then suggests the next step of
backward selection by BIC: among the refits that converged, the smaller
model with the lowest BIC, if it is lower than the BIC of the full
model, with its `fform`; its fit is in the attribute `"fits"`.

`test = "boot"` adds parametric bootstrap p-values, as
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
with `test = "boot"`: for each term, `nsim` responses are simulated from
the refit without it, both models are fitted to each of them, and
`Pr(boot)` is the proportion of the simulated likelihood ratio
statistics at least as large as the observed one. All the bootstrap fits
run in one parallel batch.

## See also

[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
to compare two fits,
[`refit`](https://emilskindersoe.github.io/gcTMB/reference/refit.md) for
a single refit.

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ trt, data = FabaHeights25)
d <- drop1(fit)
#> 
[==========>         ] 1/2  50%  0.06 s per fit (original fit took 0.05 s)  <1 s left
[====================] 2/2 100%  0.05 s per fit (original fit took 0.05 s)           
d
#> Single term deletions of the fixed effects of gcTMB model
#> fform: b1 + b2 ~ trt
#> 
#>         Df logLik    AIC    BIC   BICc      LR Pr(>LR) converged  
#> <none>     -688.9 1401.8 1441.4 1441.4                       yes  
#> b1: trt  4 -694.8 1405.6 1432.0 1432.0 11.8107   0.019       yes *
#> b2: trt  4 -690.1 1396.2 1422.6 1422.6  2.4098   0.661       yes  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> The smaller models, fform of each refit:
#>   b1: trt  b2 ~ trt
#>   b2: trt  b1 ~ trt
#> 
#> Lowest BIC: without b2: trt (BIC 1422.59, full model 1441.38). The
#> suggested simpler model is the one without it:
#>   fform = b1 ~ trt
#> fitted in attr(, "fits")[["b2: trt"]]; call drop1() on it for the next step.
# the model without the treatment on b2
fit1 <- attr(d, "fits")[["b2: trt"]]
fit1$call
#> gcTMB(form = Height ~ DAS, fform = b1 ~ trt, data = FabaHeights25, 
#>     start = list(fixef = c(115.480940716385, -1.79657617122111, 
#>     10.1843931579462, 11.1921923593777, 8.71522385762561, 30.4324014303267, 
#>     12.9539661274891, 0, 1), sigma = 7.58033099035625))
if (FALSE) { # \dontrun{
# in parallel, with parametric bootstrap tests
future::plan(future::multisession)
drop1(fit, test = "boot", nsim = 200, seed = 1)
future::plan(future::sequential)
} # }
```
