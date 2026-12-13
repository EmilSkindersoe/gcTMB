# Building a model: SCM and SAMBA

``` r

library(gcTMB)
```

[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
builds a model from a fitted gcTMB model by a selection algorithm. This
vignette shows two of them on small data sets: stepwise covariate
modelling (SCM, and its faster variant SCM+) for a model with fixed
effects only, and SAMBA for a mixed model, where it also chooses the
correlations of the random effects, the variance function and the
correlation of the residuals. The methods of
[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md):

| `method` | what it selects | how | for |
|----|----|----|----|
| `"drop"` | the terms of `fform` | backward elimination by [`drop1()`](https://rdrr.io/r/stats/add1.html) | a pre-specified design, e.g. `b1 + b2 ~ Genotype * Soil` |
| `"scm"`, `"scm+"` | candidate relations of `covariates` | forward inclusion and backward elimination by likelihood ratio tests of refits | any model, also without random effects |
| `"cossac"` | candidate relations of `covariates` | one refit at a time, in the order of tests on the random effects | models with random effects |
| `"samba"` | relations, blocks of correlated random effects, variance function, residual correlation | selection from draws of the random effects, confirmed by refits | models with random effects |

All of them refit the model many times, and the tests and intervals of
the final model are optimistic: its terms were selected on the same
data, the added ones for their large effects (Ribbing & Jonsson, 2004).
Effects of interest, e.g. the treatments of an experiment, belong in
`fform`, pre-specified, and the methods here are for the covariates
whose role is not known in advance. The *Fixed and random effects*
vignette describes the methods in more detail, and COSSAC.

## Stepwise covariate modelling for a model with fixed effects

`SorghumMaize` holds the biomass of three crops at two input levels
(water and nitrogen) in four blocks, from sowing on day 141 to the end
of the season, with one plot per crop, input and block: too few curves
for random effects, so the model has fixed effects only. The beta growth
function rises from zero at sowing, $`b_4 = 141`$, fixed, to its maximum
$`b_1`$ at the end of growth $`b_3`$, with the fastest growth at
$`b_2`$. The base model has the same curve for all plots:

``` r

fit0 <- gcTMB(Biomass ~ DOY, data = SorghumMaize, model = "beta", start = c(b4 = 141))
```

The candidates are the crop, the input level, their interaction and the
block, on each of the three estimated parameters:
`covariates = ~ Crop * Input + Block` (a formula without a left-hand
side puts the terms on every estimated parameter; `b1 + b2 ~ Crop` would
name them). SCM adds, in each forward step, the relation with the
smallest likelihood ratio p-value against the current model if it is
below `p.forward` (0.01), until none is; the backward elimination then
removes those whose p-value has risen above `p.backward` (0.001) once
the others are in. The thresholds are those of Svensson & Jonsson
(2022): conservative, so that what enters is likely real and some
modelling is left to do. An interaction is tried only once the terms it
contains are in the model on its parameter. SCM+ adds the adaptive scope
reduction of Svensson & Jonsson: from the second forward step on, the
candidates not significant in an earlier step are set aside and tried
again together at the end.

``` r

scm <- createmodel(fit0, method = "scm", covariates = ~ Crop * Input + Block,
                   progress = FALSE, verbose = FALSE)
scmplus <- createmodel(fit0, method = "scm+", covariates = ~ Crop * Input + Block,
                       progress = FALSE, verbose = FALSE)
scmplus
#> Model building by createmodel(), method = "scm+": stepwise covariate
#>   modelling (SCM+, with adaptive scope reduction)
#> Forward inclusion at p < 0.01, backward elimination at p > 0.001
#>   (likelihood ratio tests)
#> Candidate relations: b1: Crop, b1: Input, b1: Block, b1: Crop:Input,
#>   b2: Crop, b2: Input, b2: Block, b2: Crop:Input, b3: Crop, b3: Input,
#>   b3: Block, b3: Crop:Input
#> 
#> Path:
#>      Step      Term Df     LR Pr(>LR)  logLik    AIC    BIC   BICc
#>   <start>                             -716.10 1440.2 1454.0 1454.0
#>   forward  b1: Crop  2 83.871 < 2e-16 -674.16 1360.3 1381.1 1381.1
#>   forward b1: Input  1 46.742 8.1e-12 -650.79 1315.6 1339.8 1339.8
#>   forward b1: Block  3 30.686 9.9e-07 -635.45 1290.9 1325.5 1325.5
#>   forward  b2: Crop  2 20.284 3.9e-05 -625.30 1274.6 1316.2 1316.2
#>    retest  b3: Crop  2 12.037  0.0024 -619.29 1266.6 1315.1 1315.1
#>  backward  b3: Crop  2 12.037  0.0024 -625.30 1274.6 1316.2 1316.2
#> 
#> The model after each step, fform:
#>   <start>      none
#>   + b1: Crop   b1 ~ Crop
#>   + b1: Input  b1 ~ Crop + Input
#>   + b1: Block  b1 ~ Crop + Input + Block
#>   + b2: Crop   list(b1 ~ Crop + Input + Block, b2 ~ Crop)
#>   + b3: Crop   list(b1 ~ Crop + Input + Block, b2 + b3 ~ Crop)
#>   - b3: Crop   list(b1 ~ Crop + Input + Block, b2 ~ Crop)
#> 
#> Stopped:
#>   forward: no p-value below p.forward = 0.01.
#>   backward: all p-values are at most p.backward = 0.001.
#> Final model: fform = list(b1 ~ Crop + Input + Block, b2 ~ Crop) (in
#>   $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

The path lists each step: `forward`, `retest` for the step that tried
the set-aside candidates again, and `backward`, which removes a relation
that entered at p \< 0.01 but does not hold up at the stricter p \<
0.001 once the others are in. The final model is list(b1 ~ Crop +
Input + Block, b2 ~ Crop). SCM and SCM+ end at the same model here, and
SCM+ needed fewer refits:

``` r

refits <- function(cm) sum(vapply(cm$steps, nrow, numeric(1)) - 1)
c(SCM = refits(scm), "SCM+" = refits(scmplus))
#>  SCM SCM+ 
#>   52   39
identical(tail(scm$path$fform, 1), tail(scmplus$path$fform, 1))
#> [1] TRUE
```

`scmplus$steps` holds the table of every step, the candidates added one
at a time with their tests, and `scmplus$fit` the final model.
`verbose = TRUE` (the default in interactive sessions) reports each step
as it happens. `mechanistic` names terms that are never removed, and
`exploratory` relations that are searched only after the others.

## SAMBA for a mixed model

`FabaHeights26` holds the heights of 320 faba bean plants in 64 plots,
with four genotypes on two soil types, irrigated or not. To keep this
vignette fast, we take one plant per plot and five of the fourteen days
of measurement: 64 curves of five heights.

``` r

first <- tapply(as.character(FabaHeights26$Plant_ID), FabaHeights26$Plot_ID,
                function(x) sort(unique(x))[1])
faba <- subset(FabaHeights26, Plant_ID %in% first & DAS %in% c(28, 49, 69, 90, 114))
c(rows = nrow(faba), plants = length(unique(faba$Plant_ID)))
#>   rows plants 
#>    320     64
```

The base model is deliberately plain: a logistic curve with uncorrelated
random effects of each plant on the asymptote $`b_1`$ and on the time of
the fastest growth $`b_2`$, a constant residual variance and no residual
correlation. `control = list(sdreport = FALSE)` skips the covariance
matrix of the estimates, which the selection does not need, in this fit
and all the refits.

``` r

fitm <- gcTMB(Height ~ DAS, rform = list(b1 ~ 1 | Plant_ID, b2 ~ 1 | Plant_ID), data = faba,
              control = list(sdreport = FALSE))
```

SAMBA (Prague & Lavielle, 2022) learns about the right model from a
wrong one. In each iteration it draws the random effects of the plants
from their conditional distribution given the data (`nsamples` draws, 10
by default) and, from the draws alone, without refits, selects four
components of the model:

- the covariates of each parameter with random effects, by a linear
  regression of the drawn individual parameters on the candidates, with
  the hierarchy of interactions;
- the blocks of correlated random effects, e.g. `b1 + b2 ~ 1 | Plant_ID`
  for a correlated pair;
- the variance function (constant, `varPower` or `varConstPower` of the
  fitted curve, or the lognormal family) together with the correlation
  of the residuals (none, `corCAR1`, `corExp` with a nugget, `corGaus`
  with or without one), fitted to the residuals of the drawn curves.

The best three residual models are then confirmed by refits, together
with the current one, and the next iteration starts from the model with
the smallest BICc. The search stops when the selection gives the current
model again. As in SCM, a covariate enters only as a likelihood ratio
test at p \< 0.01 would, and a final backward elimination by refits
removes the relations whose p-value is above 0.001; the structures,
which are not all nested (e.g. `varPower` against the lognormal family),
are chosen by BICc, whose penalty is larger than that of AIC.
`components` chooses what SAMBA selects,
e.g. `components = c("covariates", "variance")`. The draws are random,
so [`set.seed()`](https://rdrr.io/r/base/Random.html) makes the result
reproducible, and `verbose = TRUE` reports each iteration:

``` r

set.seed(1)
sa <- createmodel(fitm, method = "samba", covariates = b1 + b2 ~ Genotype + Soil * Treatment,
                  progress = FALSE, verbose = TRUE)
#> SAMBA: selecting the covariates, the correlations of the random
#>   effects, the variance function, the correlation of the residuals (8
#>   candidate relations on b1, b2, at p < 0.01); the structures by BICc.
#> Iteration 1: the draws select + b1: Soil, + b1: Treatment, + b2:
#>   Genotype, + b2: Soil, + b2: Treatment, random effects (b1, b2),
#>   residuals varPower, none.
#> Iteration 1: refitting 4 candidate models.
#> Iteration 1: + b1: Soil, + b1: Treatment, + b2: Genotype, + b2: Soil, +
#>   b2: Treatment, random effects (b1, b2), variance varPower; BICc
#>   1856.45.
#> Iteration 2: the draws select + b2: Soil:Treatment, random effects (b1,
#>   b2), residuals varPower, none.
#> Iteration 2: refitting 3 candidate models.
#> Iteration 2: + b2: Soil:Treatment; BICc 1854.05.
#> Iteration 3: the draws select random effects (b1, b2), residuals
#>   varPower, none.
#> Iteration 3: the selection gives the current model again.
#> SAMBA stopped after 3 iterations: the selection gave the current model
#>   again; the model with the smallest BICc is iteration 2.
#> Final backward step 1: removed b2: Soil:Treatment (p = 0.0104).
#> Final backward step 2: nothing removed (all p-values are at most
#>   p.backward = 0.001).
#> Model identified by SAMBA alone: fform = list(b1 ~ Soil + Treatment, b2
#>   ~ Genotype + Soil + Treatment); rform = b1 + b2 ~ 1 | Plant_ID;
#>   residuals: varPower, uncorrelated.
```

The messages say what the draws selected in each iteration, which refits
confirmed it, what the final backward elimination removed, and at the
end the model identified by SAMBA alone, which the result keeps in
`sa$identified` (and, without `followup`, in `sa$fit`). The print shows
the path, with the blocks of random effects (`ranef`), the variance
function and the correlation of the residuals of each model:

``` r

sa
#> Model building by createmodel(), method = "samba": SAMBA, selection on
#>   10 draws of the random effects
#> Selected: covariates (regression at p < 0.01, refits removed at p > 0.001),
#>   correlations of the random effects, variance function,
#>   correlation of the residuals
#> The structures by BICc
#> Candidate relations: b1: Genotype, b1: Soil, b1: Treatment,
#>   b1: Soil:Treatment, b2: Genotype, b2: Soil, b2: Treatment,
#>   b2: Soil:Treatment
#> 
#> Path:
#>            Step               Term Df    LR Pr(>LR)   logLik    AIC    BIC
#>         <start>                                     -1004.00 2020.0 2042.6
#>     iteration 1                     9                -894.62 1819.2 1875.8
#>     iteration 2                     1                -891.34 1814.7 1875.0
#>  final backward b2: Soil:Treatment  1 6.559    0.01  -894.62 1819.2 1875.8
#>    BICc     ranef variance correlation
#>  2036.2 (b1) (b2) constant        none
#>  1856.4  (b1, b2) varPower        none
#>  1854.0  (b1, b2) varPower        none
#>  1856.4  (b1, b2) varPower        none
#> 
#> The changes of each iteration:
#>   iteration 1: + b1: Soil, + b1: Treatment, + b2: Genotype, + b2: Soil,
#>     + b2: Treatment, random effects (b1, b2), variance varPower
#>   iteration 2: + b2: Soil:Treatment
#> 
#> The model after each step, fform:
#>   <start>               none
#>   iteration 1           list(b1 ~ Soil + Treatment, b2 ~ Genotype + Soil + Treatment)
#>   iteration 2           list(b1 ~ Soil + Treatment, b2 ~ Genotype + Soil*Treatment)
#>   - b2: Soil:Treatment  list(b1 ~ Soil + Treatment, b2 ~ Genotype + Soil + Treatment)
#> 
#> Stopped:
#>   samba: the selection gave the current model again.
#>   final backward: all p-values are at most p.backward = 0.001.
#> Identified by SAMBA alone: fform = list(b1 ~ Soil + Treatment, b2 ~
#>   Genotype + Soil + Treatment); rform = b1 + b2 ~ 1 | Plant_ID;
#>   residuals: varPower, uncorrelated (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

`sa$steps` holds what each iteration evaluated: the covariate models of
each parameter, the blocks and the residual models, by criterion, and
the refits:

``` r

st <- sa$steps[["iteration 1"]]
head(st$b2, 4)
#>                                          terms criterion
#> 1                  Genotype + Soil + Treatment  282.1414
#> 2 Genotype + Soil + Treatment + Soil:Treatment  283.2328
#> 3                             Soil + Treatment  298.7071
#> 4            Soil + Treatment + Soil:Treatment  301.8132
st[["random effects"]]
#>      blocks criterion
#> 1  (b1, b2)  741.0125
#> 2 (b1) (b2)  753.1935
head(st$residuals, 5)
#>        variance     correlation criterion
#> 1      varPower            none  1562.835
#> 2      varPower         corGaus  1568.090
#> 3 varConstPower            none  1568.556
#> 4      varPower         corCAR1  1568.604
#> 5      varPower corExp (nugget)  1573.763
st$refits
#>        variance correlation criterion converged
#> 1      varPower        none  1856.446       yes
#> 2      varPower     corGaus  1861.401       yes
#> 3 varConstPower        none  1861.574       yes
#> 4      constant        none  1912.770       yes
```

The residual models ranked from the draws are only a first guess: the
residuals of drawn curves also carry the deviations of each drawn curve,
which can look like a smooth correlation, so the refits decide. A model
chosen by SAMBA is a starting point for further modelling, e.g. a check
of the relations with [`drop1()`](https://rdrr.io/r/stats/add1.html) and
of the residuals with `plot(type = "residuals")`.

### Parameters without random effects

The draws say nothing about the parameters without random effects, here
the scale $`b_3`$, so SAMBA (and COSSAC) leave relations on them out,
with a warning. `followup = "scm+"` searches them by SCM+ from the model
SAMBA identified, which stays in `$identified`:

``` r

sa3 <- createmodel(fitm, method = "samba", covariates = ~ Genotype + Soil * Treatment,
                   followup = "scm+")
sa3$identified   # the model of SAMBA alone
sa3$fit          # after SCM+ for b3
```

### A variance function of zero

A power of the fitted curve, `varPower(form = ~ fitted(.))`, is zero
where the curve is zero, and so is the standard deviation of an
observation there: the likelihood is not finite. With the default
`truncated = TRUE`, the curve is exactly zero at its start $`b_4`$ (0 by
default), so data with observations at time 0 cannot have it.
[`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
then warns, and leaves the optimiser to try;
[`varConstPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
whose constant keeps the standard deviation above zero, is the
alternative. The faba beans were first measured 28 days after sowing,
where the curves are well above zero.

## References

Prague, M. and Lavielle, M. (2022). SAMBA: a novel method for fast
automatic model building in nonlinear mixed-effects models. *CPT:
Pharmacometrics & Systems Pharmacology*, 11, 161-172.

Ribbing, J. and Jonsson, E.N. (2004). Power, selection bias and
predictive performance of the population pharmacokinetic covariate
model. *Journal of Pharmacokinetics and Pharmacodynamics*, 31, 109-134.

Svensson, R.J. and Jonsson, E.N. (2022). Efficient and relevant stepwise
covariate model building for pharmacometrics. *CPT: Pharmacometrics &
Systems Pharmacology*, 11, 1210-1222.
