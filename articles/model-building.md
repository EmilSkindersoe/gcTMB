# Building a model: SCM and SAMBA

``` r

library(gcTMB)
```

[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
builds a model from a fitted gcTMB model by a selection algorithm. This
vignette runs two of them on the same small data set and compares what
they find: stepwise covariate modelling (SCM+) selects the covariates of
the parameters, and SAMBA selects the covariates together with the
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

## The data and the base model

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

Both methods start from the same deliberately plain base model: a
logistic curve with uncorrelated random effects of each plant on the
asymptote $`b_1`$ and on the time of the fastest growth $`b_2`$ (the
double bar `||` makes them uncorrelated), no covariates, a constant
residual variance and no residual correlation.
`control = list(sdreport = FALSE)` skips the covariance matrix of the
estimates, which the selection does not need, in this fit and all the
refits.

``` r

fitm <- gcTMB(Height ~ DAS, rform = b1 + b2 ~ 1 || Plant_ID, data = faba,
              control = list(sdreport = FALSE))
```

## The candidate relations

`covariates` is the scope of the search: the largest model that each
parameter can reach, on top of the terms already in `fform`. The
selection searches between the two, the base model and the base model
with every candidate relation. Here the scope of $`b_1`$ and $`b_2`$ is

``` r

covariates = b1 + b2 ~ Genotype + Soil * Treatment
```

that is, the genotype, the soil, the irrigation and the interaction of
soil and irrigation, on each of the two parameters, eight candidate
relations. A formula without a left-hand side,
`~ Genotype + Soil * Treatment`, puts them on every estimated parameter,
and a list of formulas gives each parameter its own scope,
e.g. `list(b1 ~ Soil, b2 ~ Genotype + Soil * Treatment)`. A character
vector of terms is the same as a formula without a left-hand side, and
convenient for listing only some interactions:
`c("Genotype", "Soil", "Treatment", "Soil:Treatment", "Genotype:Treatment")`
has all three covariates and two of their interactions, but not
Genotype:Soil. A term written `"b1: Soil"` is a candidate on that
parameter only. Whatever the form, an interaction is tried only once the
terms it contains are in the model on its parameter, and a term is
removed only when no interaction in the model contains it. Terms of
`fform` that are not among the candidates stay; `mechanistic` names
candidates that are never removed, and a mechanistic term not in the
base model is added to it first, with a warning.

## Stepwise covariate modelling

SCM adds, in each forward step, the relation with the smallest
likelihood ratio p-value against the current model if it is below
`p.forward` (0.01), until none is; the backward elimination then removes
those whose p-value has risen above `p.backward` (0.001) once the others
are in. The thresholds are those of Svensson & Jonsson (2022):
conservative, so that what enters is likely real. SCM+ adds their
adaptive scope reduction: from the second forward step on, the
candidates not significant in an earlier step are set aside and tried
again together at the end, which saves many refits for usually the same
model. SCM works with or without random effects, and leaves the random
effects and the residual structure as they are in the base model.

``` r

sc <- createmodel(fitm, method = "scm+", covariates = b1 + b2 ~ Genotype + Soil * Treatment,
                  progress = FALSE, verbose = FALSE)
sc
#> Model building by createmodel(), method = "scm+": stepwise covariate
#>   modelling (SCM+, with adaptive scope reduction)
#> Forward inclusion at p < 0.01, backward elimination at p > 0.001
#>   (likelihood ratio tests)
#> Candidate relations: b1: Genotype, b1: Soil, b1: Treatment,
#>   b1: Soil:Treatment, b2: Genotype, b2: Soil, b2: Treatment,
#>   b2: Soil:Treatment
#> 
#> Path:
#>     Step          Term Df     LR Pr(>LR)   logLik    AIC    BIC   BICc
#>  <start>                                 -1004.00 2020.0 2042.6 2036.2
#>  forward b2: Treatment  1 38.017 7.0e-10  -985.00 1984.0 2010.4 2002.3
#>  forward b1: Treatment  1 27.939 1.3e-07  -971.03 1958.1 1988.2 1978.5
#>  forward      b2: Soil  1 24.303 8.2e-07  -958.87 1935.7 1969.7 1958.4
#>  forward      b1: Soil  1 23.623 1.2e-06  -947.06 1914.1 1951.8 1938.9
#>   retest  b2: Genotype  3 27.168 5.4e-06  -933.48 1893.0 1941.9 1924.2
#> 
#> The model after each step, fform:
#>   <start>          none
#>   + b2: Treatment  b2 ~ Treatment
#>   + b1: Treatment  b1 + b2 ~ Treatment
#>   + b2: Soil       list(b1 ~ Treatment, b2 ~ Treatment + Soil)
#>   + b1: Soil       b1 + b2 ~ Treatment + Soil
#>   + b2: Genotype   list(b1 ~ Treatment + Soil, b2 ~ Treatment + Soil + Genotype)
#> 
#> Stopped:
#>   forward: no p-value below p.forward = 0.01.
#>   backward: all p-values are at most p.backward = 0.001.
#> Final model: fform = list(b1 ~ Treatment + Soil, b2 ~ Treatment + Soil
#>   + Genotype) (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

The path lists each step: `forward`, `retest` for the step that tried
the set-aside candidates again, and `backward`, which removes a relation
that entered at p \< 0.01 but does not hold up at p \< 0.001 once the
others are in. `sc$steps` holds the table of every step, with the
candidates tried and their tests, and `sc$fit` the final model.
`verbose = TRUE` reports each step as it happens. SCM+ needed 25 refits.

## SAMBA

SAMBA (Prague & Lavielle, 2022) learns about the right model from a
wrong one. In each iteration it draws the random effects of the plants
from their conditional distribution given the data (`nsamples` draws, 10
by default) and, from the draws alone, without refits, selects

- the covariates of each parameter with random effects, within the scope
  of `covariates`, by a linear regression of the drawn individual
  parameters on the candidates;
- the blocks of correlated random effects;
- the variance function together with the correlation of the residuals,
  fitted to the residuals of the drawn curves.

The best three residual models are then confirmed by refits, together
with the current one, and the next iteration starts from the model with
the smallest BICc. The search stops when the selection gives the current
model again. As in SCM, a covariate enters only as a likelihood ratio
test at p \< 0.01 would, and a final backward elimination by refits
removes the relations whose p-value is above 0.001; the structures,
which are not all nested (e.g. `varPower` against the lognormal family),
are chosen by BICc, whose penalty is larger than that of AIC. The draws
are random, so [`set.seed()`](https://rdrr.io/r/base/Random.html) makes
the result reproducible. The same scope as for SCM+:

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
#> Iteration 1: refitting 4 candidate models with the selection above: (1)
#>   random effects (b1, b2), varPower, uncorrelated; (2) random effects
#>   (b1, b2), varPower, corGaus; (3) random effects (b1, b2),
#>   varConstPower, uncorrelated; (4) random effects (b1, b2), constant,
#>   uncorrelated.
#> Iteration 1: the candidates: random effects (b1, b2), varPower,
#>   uncorrelated, BICc 1856.45; random effects (b1, b2), varPower,
#>   corGaus, BICc 1861.4; random effects (b1, b2), varConstPower,
#>   uncorrelated, BICc 1861.57; random effects (b1, b2), constant,
#>   uncorrelated (residuals as now), BICc 1912.77.
#> Iteration 1: + b1: Soil, + b1: Treatment, + b2: Genotype, + b2: Soil, +
#>   b2: Treatment, random effects (b1, b2), variance varPower; BICc
#>   1856.45.
#> Iteration 2: the draws select + b2: Soil:Treatment, random effects (b1,
#>   b2), residuals varPower, none.
#> Iteration 2: refitting 3 candidate models with the selection above: (1)
#>   varPower, uncorrelated; (2) varPower, corGaus; (3) varConstPower,
#>   uncorrelated.
#> Iteration 2: the candidates: varPower, uncorrelated (residuals as now),
#>   BICc 1854.05; varPower, corGaus, BICc 1859.76; varConstPower,
#>   uncorrelated, BICc 1859.6.
#> Iteration 2: + b2: Soil:Treatment; BICc 1854.05.
#> Iteration 3: the draws select random effects (b1, b2), residuals
#>   varPower, none.
#> Iteration 3: the candidates: varPower, uncorrelated (the current
#>   model), BICc 1854.05; varConstPower, uncorrelated (fitted before),
#>   BICc 1859.6; varPower, corGaus (fitted before), BICc 1859.76.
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

## Comparing the two

The covariates of each parameter in the two final models:

``` r

covterms <- function(fit)
  lapply(c(b1 = 1, b2 = 2), function(p) sort(attr(terms(fit$fform[[p]]), "term.labels")))
str(covterms(sc$fit))
#> List of 2
#>  $ b1: chr [1:2] "Soil" "Treatment"
#>  $ b2: chr [1:3] "Genotype" "Soil" "Treatment"
identical(covterms(sc$fit), covterms(sa$fit))
#> [1] TRUE
```

and their criteria, with the base model:

``` r

criteria(base = fitm, "SCM+" = sc$fit, SAMBA = sa$fit, which = c("logLik", "df", "AIC", "BICc"))
#>           logLik df      AIC     BICc
#> base  -1004.0039  6 2020.008 2036.180
#> SCM+   -933.4792 13 1892.958 1924.243
#> SAMBA  -894.6173 15 1819.235 1856.446
```

Both methods find the same covariates, by different routes: SCM+ by
refits of the candidates one at a time, SAMBA by regressions on the
draws, with a few refits to confirm them. SAMBA’s model is far better by
BICc all the same, as it also changed the structure of the model, which
SCM+ leaves as in the base model: the variance function `varPower`, as
the residual standard deviation grows with the height, and correlated
random effects of $`b_1`$ and $`b_2`$. These two parameters account for
the difference of the log-likelihoods; the refits of the base model with
each structure alone, below, show the same. SCM+ from a base model with
these structures would compare the covariates on equal terms. The
methods need not agree, and a disagreement is worth a look:
[`anova()`](https://rdrr.io/r/stats/anova.html) of nested models, or
[`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md),
compares the candidates before choosing.

## Building the random effects and the residual structure

SAMBA selects three structures besides the covariates; `components`
chooses which, all four by default,
e.g. `components = c("ranef", "variance", "autocorrelation")` for the
structures alone, with the covariates of `fform` kept.

- **Random effects** (`"ranef"`): SAMBA chooses which random effects are
  correlated, in blocks: here `(b1, b2)`, one correlated pair, against
  `(b1) (b2)`, two uncorrelated ones. It does not add or remove random
  effects: which parameters vary between the plants is set by `rform` of
  the base model, so start with a random effect on each parameter that
  may vary, uncorrelated as here (`rform = b1 + b2 ~ 1 || Plant_ID`). In
  iteration $`k`$, blocks of up to $`k + 1`$ random effects are allowed,
  as in Prague & Lavielle (2022), and only random intercepts on one
  grouping factor are regrouped.
- **Variance function** (`"variance"`): constant,
  `varPower(form = ~ fitted(.))`, `varConstPower(form = ~ fitted(.))`,
  or the lognormal family.
- **Correlation of the residuals** (`"autocorrelation"`): none,
  `corCAR1`, `corExp` with a nugget, `corGaus` with or without a nugget,
  over the time of each individual.

SAMBA ranks every pair of a variance function and a correlation on the
residuals of the drawn curves, and refits the best three. These are
fixed candidates: other structures, e.g. `varExp`, `varIdent`, `corAR1`
or `corARMA`, are compared by hand. The residual models ranked from the
draws are only a first guess, as the residuals of drawn curves also
carry the deviations of each drawn curve, which can look like a smooth
correlation; the refits decide. `sa$steps` holds what each iteration
evaluated: the covariate models of each parameter, the blocks, the
residual models, by criterion, and the refits:

``` r

st <- sa$steps[["iteration 1"]]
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

The same structures can be built by hand, one at a time, by refits of
the base model with another `rform`, `variance` or `correlation` (see
the vignettes *Variance functions* and *Correlation structures*), and
compared by
[`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md):

``` r

fv <- refit(fitm, variance = varPower(form = ~ fitted(.)))
fr <- refit(fitm, rform = b1 + b2 ~ 1 | Plant_ID)
fc <- refit(fitm, correlation = corCAR1(form = ~ DAS | Plant_ID))
criteria(base = fitm, varPower = fv, "b1 + b2 correlated" = fr, corCAR1 = fc,
         which = c("logLik", "df", "BICc"))
#>                        logLik df     BICc
#> base               -1004.0039  6 2036.180
#> varPower            -970.5730  7 1975.087
#> b1 + b2 correlated  -979.4499  7 1991.231
#> corCAR1            -1004.0039  7 2041.948
```

Each structure is judged here without the covariates and without the
others, whereas SAMBA chooses them together, in the model of each
iteration. A model chosen by either method is a starting point for
further modelling, e.g. a check of the relations with
[`drop1()`](https://rdrr.io/r/stats/add1.html) and of the residuals with
`plot(type = "residuals")`.

## Parameters without random effects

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

## Models without random effects

COSSAC and SAMBA need random effects; SCM does not. For curves too few
for random effects, e.g. the biomass of `SorghumMaize`, one plot per
crop, input level and block, SCM+ selects the covariates of a model with
fixed effects only:

``` r

fit0 <- gcTMB(Biomass ~ DOY, data = SorghumMaize, model = "beta", start = c(b4 = 141))
createmodel(fit0, method = "scm+", covariates = ~ Crop * Input + Block)
```

## A variance function of zero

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
