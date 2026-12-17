# Building a model: SCM and SAMBA

``` r

library(gcTMB)
```

[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
builds a model from a fitted gcTMB model by a selection algorithm. This
vignette runs two of them on the full faba bean trial of 2026 and
compares the models they arrive at: stepwise covariate modelling (SCM+),
which selects the covariates of the parameters by refits, with the
random effects and the residual structure assumed; and SAMBA, which
selects the covariates together with the correlations of the random
effects, the variance function and the correlation of the residuals,
from draws of the random effects.

| `method` | what it selects | how |
|----|----|----|
| `"drop"` | the terms of `fform` | backward elimination by [`drop1()`](https://rdrr.io/r/stats/add1.html) |
| `"scm"`, `"scm+"` | candidate relations of `covariates` | forward inclusion and backward elimination by likelihood ratio tests of refits |
| `"cossac"` | candidate relations of `covariates` | one refit at a time, in the order of tests on the random effects |
| `"samba"` | relations, blocks of correlated random effects, variance function, residual correlation | selection from draws of the random effects, one refit per iteration |

All of them refit the model many times, and the tests and intervals of
the final model are optimistic: its terms were selected on the same
data, the added ones for their large effects (Ribbing & Jonsson, 2004).
Effects of interest, e.g. the treatments of an experiment, belong in
`fform`, pre-specified; here the whole design is left to the search, to
see how the two methods treat it.

## The data and the two starting models

`FabaHeights26` holds the heights of 320 faba bean plants, four
genotypes on two soil types, irrigated or not, measured on 14 days
between 28 and 122 days after sowing. The growth curve is the logistic
curve with an estimated asymmetry $`b_5`$ (the Richards curve,
`fix = c(b5 = FALSE)`), and each plant has random effects on the
asymptote $`b_1`$, the timing $`b_2`$ and the asymmetry $`b_5`$.

Both methods search the same scope: the full factorial of genotype,
irrigation (`Treatment`) and soil on each of the three parameters with
random effects, 21 candidate relations,

``` r

covariates = b1 + b2 + b5 ~ Genotype * Treatment * Soil
```

An interaction enters only once the terms it contains are in the model
on its parameter.

SCM+ refits every candidate, so its random effects and residual
structure must be chosen beforehand. Here they are assumed: the three
random effects correlated, a residual variance for each day of
measurement (`varIdent`), and a continuous-time AR(1) correlation of the
residuals of a plant over time (`corCAR1`). `restart = TRUE` restarts
the optimiser from its solution, which this model needs to pass
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
and the refits of the search inherit it.

``` r

fit_scm <- gcTMB(Height ~ DAS, data = FabaHeights26, fix = c(b5 = FALSE),
                 rform = b1 + b2 + b5 ~ 1 | Plant_ID,
                 variance = varIdent(form = ~ 1 | DAS),
                 correlation = corCAR1(form = ~ DAS | Plant_ID),
                 control = gcTMBcontrol(restart = TRUE))
```

SAMBA starts from the plain model: uncorrelated random effects (a
separate formula for each), a constant residual variance and
uncorrelated residuals. It selects the structures itself: the blocks of
correlated random effects, the variance function among `varIdent`,
`varPower` and `varExp` (and the constant variance), and the correlation
of the residuals among `corCAR1` and an exponential correlation with a
nugget, `corExp(nugget = TRUE)` (and none).

``` r

fit_samba <- gcTMB(Height ~ DAS, data = FabaHeights26, fix = c(b5 = FALSE),
                   rform = list(b1 ~ 1 | Plant_ID, b2 ~ 1 | Plant_ID, b5 ~ 1 | Plant_ID),
                   control = gcTMBcontrol(restart = TRUE))
```

## Running the searches

``` r

sc <- createmodel(fit_scm, method = "scm+",
                  covariates = b1 + b2 + b5 ~ Genotype * Treatment * Soil)
set.seed(2026)
sa <- createmodel(fit_samba, method = "samba",
                  covariates = b1 + b2 + b5 ~ Genotype * Treatment * Soil,
                  variances = list(ident = varIdent(form = ~ 1 | DAS),
                                   power = varPower(), exp = varExp()),
                  correlations = list(
                    CAR1 = corCAR1(form = ~ DAS | Plant_ID),
                    exp.nugget = corExp(form = ~ DAS | Plant_ID, nugget = TRUE)))
```

The two searches take hours, so this vignette reads their results, saved
by the script `tools/model-building-fits.R` of the package sources,
which runs the code above.

They were run with gcTMB 0.2.17; SCM+ took 27 minutes with 14 parallel
workers, and SAMBA 24 minutes on one core.

## Stepwise covariate modelling

SCM+ adds, in each forward step, the relation with the smallest
likelihood ratio p-value against the current model if it is below
`p.forward` (0.01), until none is, and then removes in backward steps
those whose p-value has risen above `p.backward` (0.001) once the others
are in (Svensson & Jonsson, 2022). From the second forward step on, it
sets aside the candidates that were not significant, and tries them
again only when no other candidate enters. The path gives each step with
its likelihood ratio test, the log-likelihood of the model after it, and
how much the step changed AIC, BIC and BICc (`dAIC`, `dBIC`, `dBICc`,
negative when the step lowered the criterion; `sc$path` has the values):

``` r

sc
#> Model building by createmodel(), method = "scm+": stepwise covariate
#>   modelling (SCM+, with adaptive scope reduction)
#> Forward inclusion at p < 0.01, backward elimination at p > 0.001
#>   (likelihood ratio tests)
#> Candidate relations: b1: Genotype, b1: Treatment, b1: Soil,
#>   b1: Genotype:Treatment, b1: Genotype:Soil, b1: Treatment:Soil,
#>   b1: Genotype:Treatment:Soil, b2: Genotype, b2: Treatment, b2: Soil,
#>   b2: Genotype:Treatment, b2: Genotype:Soil, b2: Treatment:Soil,
#>   b2: Genotype:Treatment:Soil, b5: Genotype, b5: Treatment, b5: Soil,
#>   b5: Genotype:Treatment, b5: Genotype:Soil, b5: Treatment:Soil,
#>   b5: Genotype:Treatment:Soil
#> 
#> Path:
#>     Step               Term Df      LR Pr(>LR) logLik    dAIC    dBIC   dBICc
#>  <start>                                       -11144                        
#>  forward       b2: Genotype  3 135.466 < 2e-16 -11076 -129.47 -110.36 -118.16
#>  forward           b1: Soil  1  42.071 8.8e-11 -11055  -40.07  -33.70  -36.30
#>  forward      b2: Treatment  1  20.154 7.1e-06 -11045  -18.15  -11.78  -14.39
#>  forward       b1: Genotype  3  19.466 0.00022 -11035  -13.47    5.64   -2.16
#>   retest      b1: Treatment  1 122.956 < 2e-16 -10973 -120.96 -114.59 -117.19
#>   retest           b2: Soil  1 129.014 < 2e-16 -10909 -127.01 -120.64 -123.25
#>  forward b2: Treatment:Soil  1  29.481 5.6e-08 -10894  -27.48  -21.11  -23.71
#>   retest      b5: Treatment  1  71.760 < 2e-16 -10858  -69.76  -63.39  -65.99
#>   retest b1: Treatment:Soil  1  38.375 5.8e-10 -10839  -36.37  -30.00  -32.61
#> dAIC, dBIC, dBICc: the change of the criterion from the step before (negative
#> when the step lowered it); x$path has the values.
#> 
#> The model after each step, fform:
#>   <start>               none
#>   + b2: Genotype        b2 ~ Genotype
#>   + b1: Soil            list(b1 ~ Soil, b2 ~ Genotype)
#>   + b2: Treatment       list(b1 ~ Soil, b2 ~ Genotype + Treatment)
#>   + b1: Genotype        list(b1 ~ Soil + Genotype, b2 ~ Genotype + Treatment)
#>   + b1: Treatment       list(b1 ~ Soil + Genotype + Treatment, b2 ~ Genotype +
#>                         Treatment)
#>   + b2: Soil            list(b1 ~ Soil + Genotype + Treatment, b2 ~ Genotype +
#>                         Treatment + Soil)
#>   + b2: Treatment:Soil  list(b1 ~ Soil + Genotype + Treatment, b2 ~ Genotype +
#>                         Treatment*Soil)
#>   + b5: Treatment       list(b1 ~ Soil + Genotype + Treatment, b2 ~ Genotype +
#>                         Treatment*Soil, b5 ~ Treatment)
#>   + b1: Treatment:Soil  list(b1 ~ Soil*Treatment + Genotype, b2 ~ Genotype +
#>                         Treatment*Soil, b5 ~ Treatment)
#> 
#> Not considered, as their refit failed or did not converge:
#>   forward step 1: b1: Treatment, b5: Genotype, b5: Treatment
#>   forward step 8: b5: Genotype
#> 
#> Stopped:
#>   forward: no p-value below p.forward = 0.01.
#>   backward: all p-values are at most p.backward = 0.001.
#> Final model: fform = list(b1 ~ Soil*Treatment + Genotype, b2 ~ Genotype
#>   + Treatment*Soil, b5 ~ Treatment) (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

[`summary()`](https://rdrr.io/r/base/summary.html) gives every candidate
of each step, with its test and what became of it (here the five best of
each step):

``` r

summary(sc, top = 5)
#> Model building by createmodel(), method = "scm+": stepwise covariate
#>   modelling (SCM+, with adaptive scope reduction)
#> Forward inclusion at p < 0.01, backward elimination at p > 0.001
#>   (likelihood ratio tests)
#> Candidate relations: b1: Genotype, b1: Treatment, b1: Soil,
#>   b1: Genotype:Treatment, b1: Genotype:Soil, b1: Treatment:Soil,
#>   b1: Genotype:Treatment:Soil, b2: Genotype, b2: Treatment, b2: Soil,
#>   b2: Genotype:Treatment, b2: Genotype:Soil, b2: Treatment:Soil,
#>   b2: Genotype:Treatment:Soil, b5: Genotype, b5: Treatment, b5: Soil,
#>   b5: Genotype:Treatment, b5: Genotype:Soil, b5: Treatment:Soil,
#>   b5: Genotype:Treatment:Soil
#> 
#> Selection history (steps in order; the candidate models of each, the one taken
#> first)
#> taken, discarded, refit failed or did not converge, not fitted
#> 
#> Forward step 1
#>   Candidate      Df       LR  Pr(>LR)  Outcome  
#>   b2: Genotype    3  135.466  < 2e-16  added
#>   b1: Genotype    3   92.590  < 2e-16  not added
#>   b1: Soil        1   56.016  7.2e-14  not added
#>   b2: Treatment   1   20.015  7.7e-06  not added
#>   b5: Soil        1    0.968     0.33  not added
#>   ... and 4 more (1 not added, 3 failed; top = 5)
#>   => added b2: Genotype (p = <2e-16)
#> 
#> Forward step 2
#>   Candidate      Df      LR  Pr(>LR)  Outcome  
#>   b1: Soil        1  42.071  8.8e-11  added
#>   b2: Treatment   1  34.069  5.3e-09  not added
#>   b1: Genotype    3  15.501   0.0014  not added
#>   b5: Genotype    3   9.263   0.0260  not added
#>   b5: Treatment   1   4.618   0.0316  not added
#>   ... and 1 more (1 not added; top = 5)
#>   => added b1: Soil (p = 8.8e-11)
#> 
#> Forward step 3
#>   Candidate      Df      LR  Pr(>LR)  Outcome  
#>   b2: Treatment   1  20.154  7.1e-06  added
#>   b1: Genotype    3  19.984  0.00017  not added
#>   => added b2: Treatment (p = 7.15e-06)
#> 
#> Forward step 4
#>   Candidate               Df      LR  Pr(>LR)  Outcome  
#>   b1: Genotype             3  19.466  0.00022  added
#>   b2: Genotype:Treatment   3  10.193  0.01699  not added
#>   => added b1: Genotype (p = 0.000219)
#> 
#> Forward step 5
#>   Candidate          Df     LR  Pr(>LR)  Outcome  
#>   b1: Genotype:Soil   3  5.288     0.15  not added
#>   => nothing added
#> 
#> Forward step 6 (the candidates set aside, tried again)
#>   Candidate               Df       LR  Pr(>LR)  Outcome  
#>   b1: Treatment            1  122.956  < 2e-16  added
#>   b2: Soil                 1  106.580  < 2e-16  not added
#>   b5: Treatment            1   71.688  < 2e-16  not added
#>   b5: Soil                 1   41.616  1.1e-10  not added
#>   b2: Genotype:Treatment   3   10.177    0.017  not added
#>   ... and 1 more (1 not added; top = 5)
#>   => added b1: Treatment (p = <2e-16)
#> 
#> Forward step 7
#>   Candidate               Df     LR  Pr(>LR)  Outcome  
#>   b1: Treatment:Soil       1  5.207    0.022  not added
#>   b1: Genotype:Treatment   3  6.404    0.094  not added
#>   => nothing added
#> 
#> Forward step 8 (the candidates set aside, tried again)
#>   Candidate               Df       LR  Pr(>LR)  Outcome  
#>   b2: Soil                 1  129.014  < 2e-16  added
#>   b5: Treatment            1   71.791  < 2e-16  not added
#>   b5: Soil                 1   46.979  7.2e-12  not added
#>   b2: Genotype:Treatment   3    9.177    0.027  not added
#>   b1: Genotype:Soil        3    5.869    0.118  not added
#>   ... and 1 more (1 failed; top = 5)
#>   => added b2: Soil (p = <2e-16)
#> 
#> Forward step 9
#>   Candidate           Df      LR  Pr(>LR)  Outcome  
#>   b2: Treatment:Soil   1  29.481  5.6e-08  added
#>   b2: Genotype:Soil    3   8.580    0.035  not added
#>   => added b2: Treatment:Soil (p = 5.65e-08)
#> 
#> Forward step 10 (the candidates set aside, tried again)
#>   Candidate               Df      LR  Pr(>LR)  Outcome  
#>   b5: Treatment            1  71.760  < 2e-16  added
#>   b1: Treatment:Soil       1  35.245  2.9e-09  not added
#>   b2: Genotype:Treatment   3  11.519   0.0092  not added
#>   b2: Genotype:Soil        3   9.661   0.0217  not added
#>   b5: Genotype             3   8.037   0.0452  not added
#>   ... and 3 more (3 not added; top = 5)
#>   => added b5: Treatment (p = <2e-16)
#> 
#> Forward step 11 (the candidates set aside, tried again)
#>   Candidate               Df      LR  Pr(>LR)  Outcome  
#>   b1: Treatment:Soil       1  38.375  5.8e-10  added
#>   b2: Genotype:Soil        3   9.901    0.019  not added
#>   b2: Genotype:Treatment   3   9.489    0.023  not added
#>   b5: Genotype             3   8.586    0.035  not added
#>   b1: Genotype:Soil        3   6.685    0.083  not added
#>   ... and 2 more (2 not added; top = 5)
#>   => added b1: Treatment:Soil (p = 5.84e-10)
#> 
#> Forward step 12 (the candidates set aside, tried again)
#>   Candidate               Df     LR  Pr(>LR)  Outcome  
#>   b2: Genotype:Soil        3  9.930    0.019  not added
#>   b2: Genotype:Treatment   3  9.547    0.023  not added
#>   b5: Genotype             3  8.310    0.040  not added
#>   b1: Genotype:Soil        3  7.039    0.071  not added
#>   b1: Genotype:Treatment   3  4.859    0.182  not added
#>   ... and 1 more (1 not added; top = 5)
#>   => nothing added
#> 
#> Backward step 1
#>   Candidate           Df       LR  Pr(>LR)  Outcome
#>   b1: Genotype         3   28.257  3.2e-06  kept
#>   b1: Soil:Treatment   1   38.375  5.8e-10  kept
#>   b2: Treatment:Soil   1   60.473  7.5e-15  kept
#>   b5: Treatment        1   74.890  < 2e-16  kept
#>   b2: Genotype         3  137.167  < 2e-16  kept
#>   => nothing removed
#> 
#> Stopped:
#>   forward: no p-value below p.forward = 0.01.
#>   backward: all p-values are at most p.backward = 0.001.
#> Final model: fform = list(b1 ~ Soil*Treatment + Genotype, b2 ~ Genotype
#>   + Treatment*Soil, b5 ~ Treatment) (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

## SAMBA

SAMBA (Prague & Lavielle, 2022) learns about the right model from a
wrong one. In each iteration it draws the random effects of the plants
from their conditional distribution given the data, and from the draws
alone, without refits, selects by BICc the covariates of each parameter
with random effects, the blocks of correlated random effects (at most k
random effects in a block in iteration k, so none in the first) and the
residual model. The model with the selected components is fitted once,
and the next iteration starts from it, until the selection gives the
current model again. The path, with the change of the criteria in each
iteration, and the blocks (`ranef`), the variance function and the
correlation of the residuals it selected:

``` r

sa
#> Model building by createmodel(), method = "samba": SAMBA, selection on
#>   10 draws of the random effects
#> Selected: covariates (BICc), correlations of the random effects,
#>   variance function, correlation of the residuals
#> The structures by BICc
#> Candidate relations: b1: Genotype, b1: Treatment, b1: Soil,
#>   b1: Genotype:Treatment, b1: Genotype:Soil, b1: Treatment:Soil,
#>   b1: Genotype:Treatment:Soil, b2: Genotype, b2: Treatment, b2: Soil,
#>   b2: Genotype:Treatment, b2: Genotype:Soil, b2: Treatment:Soil,
#>   b2: Genotype:Treatment:Soil, b5: Genotype, b5: Treatment, b5: Soil,
#>   b5: Genotype:Treatment, b5: Genotype:Soil, b5: Treatment:Soil,
#>   b5: Genotype:Treatment:Soil
#> 
#> Path:
#>         Step Df LR Pr(>LR) logLik     dAIC     dBIC    dBICc          ranef
#>      <start>               -12783                            (b1) (b2) (b5)
#>  iteration 1 14            -11247 -3043.63 -2954.45 -2985.67 (b1) (b2) (b5)
#>  iteration 2  2            -11188  -113.16  -100.42  -103.02  (b1, b2) (b5)
#>  variance  correlation
#>  constant uncorrelated
#>     power         CAR1
#>     power   exp.nugget
#> dAIC, dBIC, dBICc: the change of the criterion from the step before (negative
#> when the step lowered it); x$path has the values.
#> 
#> The changes of each iteration:
#>   iteration 1: + b1: Genotype, + b1: Treatment, + b1: Soil,
#>     + b1: Soil:Treatment, + b2: Genotype, + b2: Treatment, + b2: Soil,
#>     + b2: Soil:Treatment, variance power, correlation CAR1
#>   iteration 2: random effects (b1, b2) (b5), correlation exp.nugget
#> 
#> The model after each step, fform:
#>   <start>      none
#>   iteration 1  b1 + b2 ~ Genotype + Treatment*Soil
#>   iteration 2  b1 + b2 ~ Genotype + Treatment*Soil
#> 
#> Stopped:
#>   samba: the selection gave the current model again.
#> Identified by SAMBA alone: fform = b1 + b2 ~ Genotype + Treatment*Soil;
#>   rform = list(b1 + b2 ~ 1 | Plant_ID, b5 ~ 1 | Plant_ID); residuals:
#>   varPower, corExp (nugget) (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

and the candidates of each iteration, by component:

``` r

summary(sa, top = 5)
#> Model building by createmodel(), method = "samba": SAMBA, selection on
#>   10 draws of the random effects
#> Selected: covariates (BICc), correlations of the random effects,
#>   variance function, correlation of the residuals
#> The structures by BICc
#> Candidate relations: b1: Genotype, b1: Treatment, b1: Soil,
#>   b1: Genotype:Treatment, b1: Genotype:Soil, b1: Treatment:Soil,
#>   b1: Genotype:Treatment:Soil, b2: Genotype, b2: Treatment, b2: Soil,
#>   b2: Genotype:Treatment, b2: Genotype:Soil, b2: Treatment:Soil,
#>   b2: Genotype:Treatment:Soil, b5: Genotype, b5: Treatment, b5: Soil,
#>   b5: Genotype:Treatment, b5: Genotype:Soil, b5: Treatment:Soil,
#>   b5: Genotype:Treatment:Soil
#> 
#> Selection history (iterations in order; the candidate models of each, the one
#> taken first)
#> taken, discarded, refit failed or did not converge, not fitted
#> 
#> Iteration 1
#>   covariates of b1:
#>     Candidate                                         criterion  Outcome     
#>     Genotype + Treatment + Soil + Treatment:Soil        2342.45  selected
#>     Genotype + Treatment + Soil + Genotype:Treatment    2355.49  not selected
#>       + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Soil +       2356.58  not selected
#>       Treatment:Soil
#>     Treatment + Soil + Treatment:Soil                   2358.30  not selected
#>     Genotype + Treatment + Soil + Genotype:Treatment    2369.59  not selected
#>       + Genotype:Soil + Treatment:Soil
#>     ... and 14 more (14 not selected; top = 5)
#>   covariates of b2:
#>     Candidate                                         criterion  Outcome     
#>     Genotype + Treatment + Soil + Treatment:Soil        1336.90  selected
#>     Genotype + Treatment + Soil + Genotype:Treatment    1342.26  not selected
#>       + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Soil +       1348.25  not selected
#>       Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment    1353.37  not selected
#>       + Genotype:Soil + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment    1367.46  not selected
#>       + Genotype:Soil + Treatment:Soil +
#>       Genotype:Treatment:Soil
#>     ... and 14 more (14 not selected; top = 5)
#>   covariates of b5:
#>     Candidate                          criterion  Outcome     
#>     none                                -6031.85  selected
#>     Treatment                           -6027.72  not selected
#>     Soil                                -6026.71  not selected
#>     Treatment + Soil                    -6022.58  not selected
#>     Treatment + Soil + Treatment:Soil   -6016.94  not selected
#>     ... and 14 more (14 not selected; top = 5)
#>   blocks of correlated random effects:
#>     Candidate       criterion  Outcome 
#>     (b1) (b2) (b5)   -2421.72  selected
#>   residual model (variance, correlation):
#>     Candidate            criterion  Outcome     
#>     power, CAR1           21233.73  selected
#>     power, exp.nugget     21237.49  not selected
#>     ident, exp.nugget     21243.38  not selected
#>     power, uncorrelated   21526.62  not selected
#>     exp, CAR1             21528.60  not selected
#>     ... and 7 more (7 not selected; top = 5)
#>   => refitted with + b1: Genotype, + b1: Treatment, + b1: Soil, + b1:
#>      Soil:Treatment, + b2: Genotype, + b2: Treatment, + b2: Soil, + b2:
#>      Soil:Treatment, variance power, correlation CAR1; BICc 22631.05
#> 
#> Iteration 2
#>   covariates of b1:
#>     Candidate                                         criterion  Outcome     
#>     Genotype + Treatment + Soil + Treatment:Soil        2244.92  selected
#>     Genotype + Treatment + Soil + Genotype:Treatment    2258.08  not selected
#>       + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Soil +       2259.91  not selected
#>       Treatment:Soil
#>     Treatment + Soil + Treatment:Soil                   2269.35  not selected
#>     Genotype + Treatment + Soil + Genotype:Treatment    2273.04  not selected
#>       + Genotype:Soil + Treatment:Soil
#>     ... and 14 more (14 not selected; top = 5)
#>   covariates of b2:
#>     Candidate                                         criterion  Outcome     
#>     Genotype + Treatment + Soil + Treatment:Soil         977.31  selected
#>     Genotype + Treatment + Soil + Genotype:Treatment     982.49  not selected
#>       + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Soil +        988.48  not selected
#>       Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment     993.42  not selected
#>       + Genotype:Soil + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment    1008.68  not selected
#>       + Genotype:Soil + Treatment:Soil +
#>       Genotype:Treatment:Soil
#>     ... and 14 more (14 not selected; top = 5)
#>   covariates of b5:
#>     Candidate                          criterion  Outcome     
#>     none                                -6133.30  selected
#>     Soil                                -6129.30  not selected
#>     Treatment                           -6127.77  not selected
#>     Treatment + Soil                    -6123.77  not selected
#>     Treatment + Soil + Treatment:Soil   -6118.01  not selected
#>     ... and 14 more (14 not selected; top = 5)
#>   blocks of correlated random effects:
#>     Candidate       criterion  Outcome     
#>     (b1, b2) (b5)    -2995.06  selected
#>     (b1) (b2) (b5)   -2980.28  not selected
#>     (b1) (b2, b5)    -2976.78  not selected
#>     (b1, b5) (b2)    -2975.47  not selected
#>   residual model (variance, correlation):
#>     Candidate          criterion  Outcome     
#>     power, exp.nugget   21411.31  selected
#>     power, CAR1         21444.31  not selected
#>     exp, exp.nugget     21677.66  not selected
#>     exp, CAR1           21695.09  not selected
#>     ident, exp.nugget   21877.42  not selected
#>     ... and 7 more (7 not selected; top = 5)
#>   => refitted with random effects (b1, b2) (b5), correlation
#>      exp.nugget; BICc 22528.03
#> 
#> Iteration 3
#>   covariates of b1:
#>     Candidate                                         criterion  Outcome     
#>     Genotype + Treatment + Soil + Treatment:Soil        2125.59  selected
#>     Genotype + Treatment + Soil + Genotype:Treatment    2137.18  not selected
#>       + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Soil +       2140.65  not selected
#>       Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment    2152.20  not selected
#>       + Genotype:Soil + Treatment:Soil
#>     Treatment + Soil + Treatment:Soil                   2154.33  not selected
#>     ... and 14 more (14 not selected; top = 5)
#>   covariates of b2:
#>     Candidate                                         criterion  Outcome     
#>     Genotype + Treatment + Soil + Treatment:Soil         755.48  selected
#>     Genotype + Treatment + Soil + Genotype:Treatment     762.02  not selected
#>       + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Soil +        768.99  not selected
#>       Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment     775.40  not selected
#>       + Genotype:Soil + Treatment:Soil
#>     Genotype + Treatment + Soil + Genotype:Treatment     788.21  not selected
#>       + Genotype:Soil + Treatment:Soil +
#>       Genotype:Treatment:Soil
#>     ... and 14 more (14 not selected; top = 5)
#>   covariates of b5:
#>     Candidate         criterion  Outcome     
#>     none               -6086.21  selected
#>     Soil               -6082.77  not selected
#>     Treatment          -6080.50  not selected
#>     Treatment + Soil   -6077.05  not selected
#>     Genotype           -6074.57  not selected
#>     ... and 14 more (14 not selected; top = 5)
#>   blocks of correlated random effects:
#>     Candidate       criterion  Outcome     
#>     (b1, b2) (b5)    -3367.27  selected
#>     (b1, b2, b5)     -3355.82  not selected
#>     (b1) (b2) (b5)   -3274.36  not selected
#>     (b1) (b2, b5)    -3268.63  not selected
#>     (b1, b5) (b2)    -3268.61  not selected
#>   residual model (variance, correlation):
#>     Candidate          criterion  Outcome     
#>     power, exp.nugget   21859.26  selected
#>     power, CAR1         22053.55  not selected
#>     exp, exp.nugget     22138.87  not selected
#>     exp, CAR1           22269.79  not selected
#>     ident, exp.nugget   22670.53  not selected
#>     ... and 7 more (7 not selected; top = 5)
#>   => stopped: the selection gave the current model again
#> 
#> Stopped:
#>   samba: the selection gave the current model again.
#> Identified by SAMBA alone: fform = b1 + b2 ~ Genotype + Treatment*Soil;
#>   rform = list(b1 + b2 ~ 1 | Plant_ID, b5 ~ 1 | Plant_ID); residuals:
#>   varPower, corExp (nugget) (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

### Parameters without random effects: `followup`

SAMBA selects the covariates of a parameter from the drawn random
effects of that parameter, so it searches only the parameters with
random effects, and the scope above was chosen to match. The rate
$`b_3`$ has no random effects: listed among the covariates, its
relations are left out by SAMBA, with a warning, unless `followup`
searches them. `followup = "scm+"` searches them afterwards by SCM+,
from the model SAMBA identified, with its random effects and residual
structure as they are, so that only the candidates on $`b_3`$ are
refitted:

``` r

set.seed(2026)
sa_b3 <- createmodel(fit_samba, method = "samba",
                     covariates = b1 + b2 + b3 + b5 ~ Genotype * Treatment * Soil,
                     variances = list(ident = varIdent(form = ~ 1 | DAS),
                                      power = varPower(), exp = varExp()),
                     correlations = list(
                       CAR1 = corCAR1(form = ~ DAS | Plant_ID),
                       exp.nugget = corExp(form = ~ DAS | Plant_ID, nugget = TRUE)),
                     followup = "scm+")
sa_b3$identified   # the model of SAMBA alone, before SCM+ on b3
```

The path lists the iterations of SAMBA, followed by the steps of SCM+ on
$`b_3`$, with the thresholds of SCM+ (`p.forward` and `p.backward`).
`followup = "scm"` uses SCM without the scope reduction, and COSSAC
(`method = "cossac"`) takes `followup` in the same way.

## Comparing the two

The covariates of each parameter in the two final models:

``` r

# the terms of each parameter, the covariates of an interaction sorted
covterms <- function(fit)
  lapply(c(b1 = 1, b2 = 2, b5 = 5), function(p){
    tl <- attr(terms(fit$fform[[p]]), "term.labels")
    sort(vapply(strsplit(tl, ":"), function(v) paste(sort(v), collapse = ":"), ""))
  })
str(list("SCM+" = covterms(sc$fit), SAMBA = covterms(sa$fit)))
#> List of 2
#>  $ SCM+ :List of 3
#>   ..$ b1: chr [1:4] "Genotype" "Soil" "Soil:Treatment" "Treatment"
#>   ..$ b2: chr [1:4] "Genotype" "Soil" "Soil:Treatment" "Treatment"
#>   ..$ b5: chr "Treatment"
#>  $ SAMBA:List of 3
#>   ..$ b1: chr [1:4] "Genotype" "Soil" "Soil:Treatment" "Treatment"
#>   ..$ b2: chr [1:4] "Genotype" "Soil" "Soil:Treatment" "Treatment"
#>   ..$ b5: chr(0)
```

their random effects and residual structures:

``` r

sapply(list("SCM+" = sc$fit, SAMBA = sa$fit), function(f)
  c(rform = paste(deparse(f$call$rform), collapse = ""),
    variance = deparse(f$call$variance[[1]]),
    correlation = deparse(f$call$correlation[[1]])))
#>             SCM+                         
#> rform       "b1 + b2 + b5 ~ 1 | Plant_ID"
#> variance    "varIdent"                   
#> correlation "corCAR1"                    
#>             SAMBA                                            
#> rform       "list(b1 + b2 ~ 1 | Plant_ID, b5 ~ 1 | Plant_ID)"
#> variance    "varPower"                                       
#> correlation "corExp"
```

and their criteria, with the two starting models:

``` r

criteria("SCM+ start" = fit_scm, "SCM+" = sc$fit,
         "SAMBA start" = fit_samba, SAMBA = sa$fit,
         which = c("logLik", "df", "AIC", "BIC", "BICc"))
#>                logLik df      AIC      BIC     BICc
#> SCM+ start  -11143.54 25 22337.09 22496.33 22472.92
#> SCM+        -10839.17 38 21754.34 21996.40 21939.16
#> SAMBA start -12782.69  8 25581.37 25632.33 25616.72
#> SAMBA       -11188.29 24 22424.58 22577.46 22528.03
```

The two methods agree on most of the covariate model: the genotype, the
irrigation, the soil and the interaction of irrigation and soil on both
the asymptote $`b_1`$ and the timing $`b_2`$, and no interaction with
the genotype. SCM+ found them by refitting candidates one at a time,
SAMBA by regressions of the drawn individual parameters, with a single
refit per iteration. They differ in two places.

**The asymmetry.** SCM+ adds the irrigation on $`b_5`$, SAMBA leaves
$`b_5`$ without covariates. To see which components make the difference,
each model’s covariates can be fitted with the other’s random effects
and residual structures (`start = NULL`, as the call of a fit from
[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
holds the starting values of its last refit, which do not fit another
`fform`):

``` r

cross_scm <- refit(sc$fit, fform = b1 + b2 ~ Genotype + Treatment * Soil, start = NULL)
cross_samba <- refit(sa$fit, start = NULL,
                     fform = list(b1 ~ Genotype + Treatment * Soil,
                                  b2 ~ Genotype + Treatment * Soil,
                                  b5 ~ Treatment))
anova(cross_scm, sc$fit)
#> Likelihood ratio tests of gcTMB models
#> 
#>           npar   AIC   BIC logLik deviance    LR Df   Pr(>LR)    
#> cross_scm   37 21827 22063 -10877    21753                       
#> sc$fit      38 21754 21996 -10839    21678 74.89  1 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
anova(sa$fit, cross_samba)
#> Likelihood ratio tests of gcTMB models
#> 
#>             npar   AIC   BIC logLik deviance     LR Df   Pr(>LR)    
#> sa$fit        24 22425 22578 -11188    22377                        
#> cross_samba   25 22354 22513 -11152    22304 72.496  1 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The irrigation on $`b_5`$ is clearly significant with either structure.
SAMBA misses it because it selects the covariates of $`b_5`$ from the
drawn random effects of $`b_5`$, and in its model these hardly vary
between the plants: the standard deviation of the random effect of
$`b_5`$ is estimated close to zero (`VarCorr(sa$fit)`), so the draws sit
at the population value, and the effect of the irrigation cannot show in
them. SCM+ tests the relation by the likelihood of the data, where it
shows. This is the weakness of the methods that select from the random
effects, for a parameter whose random effects are poorly determined.

**The structures.** SCM+ was given correlated random effects of all
three parameters, a variance for each day and a CAR1 correlation; SAMBA
chose a block of correlated $`b_1`$ and $`b_2`$ with an independent
$`b_5`$, a variance that is a power of the fitted curve, and an
exponential correlation with a nugget. The criteria of the four models:

``` r

criteria("SCM+" = sc$fit, "SAMBA covariates, SCM+ structures" = cross_scm,
         "SCM+ covariates, SAMBA structures" = cross_samba, SAMBA = sa$fit,
         which = c("logLik", "df", "AIC", "BICc"))
#>                                      logLik df      AIC     BICc
#> SCM+                              -10839.17 38 21754.34 21939.16
#> SAMBA covariates, SCM+ structures -10876.62 37 21827.23 22008.29
#> SCM+ covariates, SAMBA structures -11152.04 25 22354.08 22461.30
#> SAMBA                             -11188.29 24 22424.58 22528.03
```

Whatever the covariates, the structures that SCM+ assumed fit far
better, by about 300 in the log-likelihood for 13 more parameters. The
variance function makes the difference. The variance of each day
(`varIdent`) has a day, 83 days after sowing, with a residual standard
deviation many times that of the first day, which a smooth power of the
fitted curve cannot follow (`sc$fit$call$variance`). SAMBA’s model with
`varIdent` instead of `varPower`, its correlation structure and random
effects unchanged:

``` r

samba_ident <- refit(sa$fit, variance = varIdent(form = ~ 1 | DAS), start = NULL)
criteria(SAMBA = sa$fit, "SAMBA with varIdent" = samba_ident, "SCM+" = sc$fit,
         which = c("logLik", "df", "BICc"))
#>                        logLik df     BICc
#> SAMBA               -11188.29 24 22528.03
#> SAMBA with varIdent -10826.92 36 21905.73
#> SCM+                -10839.17 38 21939.16
isTRUE(converged(samba_ident))
#> [1] FALSE
cat(strwrap(attr(converged(samba_ident), "reasons"), 90), sep = "\n")
#> the optimiser did not converge: false convergence (8): the optimiser could not make
#> further progress although the gradient is not close to zero, often from a likelihood that
#> is very flat in some direction or not smooth; the fit may still be at the maximum; see
#> the section "Messages of the optimiser" of ?converged. Fix: control=list(restart=TRUE)
#> shows whether the fit is at the maximum all the same; otherwise try other starting values
#> (start, or a grid search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a
#> large scale, covariates on similar scales, or a simpler model (see the weakest direction
#> in summary(fit)).
#> the Hessian is not positive definite; flat direction: var_par:90 (+0.80), b1:(Intercept)
#> (+0.34), b1:TreatmentNotIrrigated:SoilSandy (-0.28), b1:GenotypeStella (-0.22)
#> the largest absolute gradient is 0.034
```

With the variance of each day, SAMBA’s model gains more than 350 in the
log-likelihood, and with its exponential correlation with a nugget it
reaches that of SCM+ with fewer parameters. The fit does not pass
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
though: the likelihood is flat in some directions, so this combination
of a variance for each day and a nugget, which both describe the
residual variance, is not well determined by the data. SAMBA had
`varIdent` among its candidates, but selects the residual model from the
residuals of the drawn curves, and in its first iteration, from a model
without covariates, the power of the fitted curve won; once a structure
is in the current model, SAMBA only changes it when the draws of a later
iteration select another.

**The cost.** SCM+ refitted the model for every candidate of every step,
in parallel on 14 workers; SAMBA fitted the model three times, on one
core, in about the same time. For a first model, SAMBA’s selection of
all the components at once is cheap and close here in its covariates; a
few likelihood ratio tests of what it left out, the candidates on a
parameter with little random variation and the other residual
structures, check it. The two methods point to the same covariates for
the design, `b1 + b2 ~ Genotype + Treatment * Soil`, with the irrigation
on $`b_5`$ as the one relation SAMBA could not see, while the choice of
the residual structure is best settled by refits of the few candidates,
not by either search alone.

## References

Jonsson EN, Karlsson MO (1998). Automated covariate model building
within NONMEM. Pharmaceutical Research 15:1463-1468.

Prague M, Lavielle M (2022). SAMBA: a novel method for fast automatic
model building in nonlinear mixed-effects models. CPT: Pharmacometrics &
Systems Pharmacology 11:161-172.

Ribbing J, Jonsson EN (2004). Power, selection bias and predictive
performance of the population pharmacokinetic covariate model. Journal
of Pharmacokinetics and Pharmacodynamics 31:109-134.

Svensson RJ, Jonsson EN (2022). Efficient and relevant stepwise
covariate model building for pharmacometrics. CPT: Pharmacometrics &
Systems Pharmacology 11:1210-1222.
