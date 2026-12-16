# Fixed and random effects

This vignette covers covariates (fixed effects) and random effects of
the parameters of the growth curves, and likelihood ratio tests of their
inclusion, for a height-diameter model of Scots pine trees, for the
heights of faba bean plants under a numeric treatment and in a factorial
field trial, and for counts of pods of faba bean plants. The growth
models and their parameters are introduced in the vignette *Growth
models and their parameters*.

## The height-diameter model

The heights of the pines of `PineHeightDiameter` (see
[`?PineHeightDiameter`](https://emilskindersoe.github.io/gcTMB/reference/PineHeightDiameter.md))
grow with their diameter towards an asymptote, from the breast height of
1.3 m at which the diameter is measured. The Chapman-Richards curve
(Richards, 1959; Kuželka and Marušák, 2015; see the vignette *Growth
models and their parameters*) with the intercept $`b_4 = 1.3`$ fixed
describes this, with the asymptote $`b_1`$ above breast height, the rate
$`b_2`$ and the shape $`b_3`$.

``` r

library(gcTMB)
library(ggplot2)
fit <- gcTMB(Height ~ DBH, data = PineHeightDiameter, model = "chapmanrichards", start = c(b4 = 1.3))
summary(fit)
#> Call:
#> gcTMB(form = Height ~ DBH, data = PineHeightDiameter, start = c(b4 = 1.3), 
#>     model = "chapmanrichards")
#> 
#> Model:  chapmanrichards
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 1678
#> Log-likelihood: -3872 (df = 4), AIC: 7752, BIC: 7774
#> 
#> Coefficients:
#>                 Estimate Std. Error t value Pr(>|t|)    
#> b1:(Intercept) 45.718676   5.905109   7.742 1.68e-14 ***
#> --------------------------------------------------------
#> b2:(Intercept)  0.019653   0.004045   4.859 1.29e-06 ***
#> --------------------------------------------------------
#> b3:(Intercept)  1.059781   0.043127  24.574  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> Fixed: b4:(Intercept) = 1.3
#> 
#> Residual standard deviation: 2.434 on 1675 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 0.00029
ggplot(PineHeightDiameter, aes(x = DBH, y = Height, colour = Dmean)) +
  geom_point(size = 0.8) +
  scale_colour_gcTMB(discrete = FALSE) +
  labs(x = "Diameter at breast height (cm)", y = "Height (m)", colour = "Mean diameter\nof the plot (cm)",
       title = "1678 Scots pines on 56 plots") +
  theme_gcTMB()
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-1-1.png)

## Covariates and random effects

Covariates on the parameters are given by `fform`, e.g. `b1 ~ Dmean` for
an asymptote that depends on the mean diameter of the plot: trees of the
same diameter are taller in plots of larger trees, a generalised
height-diameter model. Random effects are given by `rform`,
e.g. `b1 + b2 ~ 1 | Plot` for correlated random effects of each plot on
the asymptote and on the rate, which account for the trees of a plot
sharing their site and stand.

``` r

fitdm <- gcTMB(Height ~ DBH, fform = b1 ~ Dmean, data = PineHeightDiameter, model = "chapmanrichards",
               start = c(b4 = 1.3))
fitre <- gcTMB(Height ~ DBH, fform = b1 ~ Dmean, rform = b1 + b2 ~ 1 | Plot, data = PineHeightDiameter,
               model = "chapmanrichards", start = c(b4 = 1.3))
summary(fitre)
#> Call:
#> gcTMB(form = Height ~ DBH, fform = b1 ~ Dmean, rform = b1 + b2 ~ 
#>     1 | Plot, data = PineHeightDiameter, start = c(b4 = 1.3), 
#>     model = "chapmanrichards")
#> 
#> Model:  chapmanrichards
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 1678, groups: Plot 56
#> Log-likelihood: -2541 (df = 8), AIC: 5098, BIC: 5142
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept) 8.647058   1.117374   7.739 1.00e-14 ***
#> b1:Dmean       0.495045   0.064643   7.658 1.89e-14 ***
#> -------------------------------------------------------
#> b2:(Intercept) 0.138444   0.009514  14.551  < 2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept) 1.399270   0.060408  23.164  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> Unadjusted Wald tests; tests of the differences between curves adjusted for their number: partest().
#> Fixed: b4:(Intercept) = 1.3
#> 
#> Random effects:
#>  Groups Name Std.Dev. Corr 
#>  Plot   b1   4.31          
#>         b2   0.05     -0.90
#> 
#> Residual standard deviation: 0.9868
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 0.0031
```

### Testing the fixed effects

Likelihood ratio tests by
[`anova()`](https://rdrr.io/r/stats/anova.html) compare nested models,
here with and without the effect of the mean diameter.
[`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
fits a model again with some of its components changed and all its other
arguments reused, here without `fform`:

``` r

fitre0 <- refit(fitre, fform = NULL)
anova(fitre0, fitre)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar    AIC    BIC  logLik deviance     LR Df   Pr(>LR)    
#> fitre0    7 5140.9 5178.9 -2563.5   5126.9                        
#> fitre     8 5098.3 5141.7 -2541.2   5082.3 44.594  1 2.424e-11 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

For gaussian (and lognormal) models without random effects, `test = "F"`
gives F-tests as for [`nls()`](https://rdrr.io/r/stats/nls.html): the
reduction of the residual sum of squares per additional parameter,
divided by the residual mean square of the larger model. The F-test
accounts for the estimation of the residual variance, which the
likelihood ratio test does not, and is preferable for small data sets;
here for the models without random effects:

``` r

anova(fit, fitdm, test = "F")
#> F-tests of gcTMB models
#> 
#>       npar    AIC    BIC  logLik Res.Df    RSS      F Df    Pr(>F)    
#> fit      4 7752.3 7774.0 -3872.1   1675 9923.6                        
#> fitdm    5 7052.0 7079.1 -3521.0   1674 6530.0 869.99  1 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The model without random effects treats the 1678 trees as independent,
while the trees of a plot are alike, so its tests are too optimistic;
the test with the random effects is the one to use.

### Dropping terms of a factorial design

A designed experiment is usually analysed with the full factorial model
first, e.g. the soil type, the genotype and their interaction and the
irrigation of the faba bean plants of `FabaHeights26` on the asymptote
$`b_1`$ and the time of the maximum growth rate $`b_2`$, with random
effects of the plants. [`drop1()`](https://rdrr.io/r/stats/add1.html)
simplifies it one step: for every term that can be removed, it fits the
model again without it and compares the refit with the full model.

``` r

fitf <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Soil * Genotype + Treatment,
              rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26,
              control = gcTMBcontrol(restart = TRUE))
d <- drop1(fitf)
d
#> Single term deletions of the fixed effects of gcTMB model
#> fform: b1 + b2 ~ Soil * Genotype + Treatment
#> 
#>                   Df logLik   AIC   BIC  BICc       LR Pr(>LR) converged    
#> <none>               -12583 25213 25359 25305                        yes    
#> b1: Treatment      1 -12665 25374 25514 25462 162.7936  <2e-16       yes ***
#> b1: Soil:Genotype  3 -12585 25210 25337 25290   2.9098    0.41       yes    
#> b2: Treatment      1 -12705 25455 25595 25543 244.1296  <2e-16       yes ***
#> b2: Soil:Genotype  3 -12586 25211 25338 25292   4.2410    0.24       yes    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> The smaller models, fform of each refit:
#>   b1: Treatment      list(b1 ~ Soil*Genotype, b2 ~ Soil*Genotype + Treatment)
#>   b1: Soil:Genotype  list(b1 ~ Soil + Genotype + Treatment, b2 ~ Soil*Genotype + Treatment)
#>   b2: Treatment      list(b1 ~ Soil*Genotype + Treatment, b2 ~ Soil*Genotype)
#>   b2: Soil:Genotype  list(b1 ~ Soil*Genotype + Treatment, b2 ~ Soil + Genotype + Treatment)
#> 
#> Lowest BIC: without b1: Soil:Genotype (BIC 25337.1, full model
#> 25359.3). The suggested simpler model is the one without it:
#>   fform = list(b1 ~ Soil + Genotype + Treatment, b2 ~ Soil*Genotype + Treatment)
#> fitted in attr(, "fits")[["b1: Soil:Genotype"]]; call drop1() on it for the next step.
```

The terms follow the principle of marginality, as
[`drop1()`](https://rdrr.io/r/stats/add1.html) of linear models: a term
can be removed only if no other term of its parameter contains it, so
`Soil * Genotype` offers its interaction but not the main effects of the
soil and the genotype, which go only once the interaction is gone. Each
parameter is handled on its own: the formula `b1 + b2 ~ ...` is split,
and a term can be dropped from $`b_1`$ while it stays on $`b_2`$ (rows
`b1: ...` and `b2: ...`). Removing the last term of a parameter leaves
its intercept, also for a formula without one, e.g. `~ Genotype - 1`.
Only fixed effects are dropped, as the tests of random effects are on
the boundary of the parameter space.

Each refit is `refit(fitf, fform = ..., startfrom = "fit")`: it starts
from the estimates of the full model and reuses its other arguments
(here `restart = TRUE`), and the refits run in parallel after
`future::plan(future::multisession)` (see
[`?gcTMB_parallel`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)).
The columns are the number of coefficients removed (Df), the
log-likelihood and the criteria of each refit, and the likelihood ratio
statistic against the full model with its p-value, the same as
[`anova()`](https://rdrr.io/r/stats/anova.html) of the two fits gives.
BICc (Delattre, Lavielle and Poursat, 2014; see
[`?criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md))
counts the coefficients of the parameters with random effects, here all
those of $`b_1`$ and $`b_2`$, with the logarithm of the 320 plants
instead of that of the 4315 observations, so for the fixed effects of a
design with repeated measurements it penalises by the number of
experimental units. The column `converged` flags fits that fail
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
whose tests and criteria are not reliable; the reasons are in
`attr(d, "reasons")`.

The refits are kept in `attr(d, "fits")`, named by the rows, so the next
step starts from the model without the term chosen, the one with the
largest p-value or whose removal lowers the chosen criterion the most:

``` r

fitf1 <- attr(d, "fits")[["b1: Soil:Genotype"]]
drop1(fitf1)
```

`scope` restricts the terms, e.g. `drop1(fitf, scope = "Treatment")` for
the irrigation on both parameters, and `test = "boot"` adds parametric
bootstrap p-values as `anova(test = "boot")`, from responses simulated
from each smaller model; all its fits run in one parallel batch:

``` r

future::plan(future::multisession)
drop1(fitf, test = "boot", nsim = 500, seed = 1)
future::plan(future::sequential)
```

The tests of a model chosen by repeated
[`drop1()`](https://rdrr.io/r/stats/add1.html) steps on the same data
are optimistic, as the dropped terms were selected for their small
effects.

### Backward elimination with `createmodel()`

[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
builds a model by a selection algorithm. Its `method = "drop"` (the
default) repeats the [`drop1()`](https://rdrr.io/r/stats/add1.html)
steps until nothing more can be dropped: each round removes the term
with the largest likelihood ratio p-value above `p.drop` (0.05 by
default), or, with `criterion = "AIC"`, `"BIC"` or `"BICc"`, the term
whose removal lowers that criterion the most, as long as one does.
Marginality holds at every round, each parameter is handled on its own,
and the terms of `mechanistic` are never offered for removal, together
with the terms they contain: here the genotype stays on both parameters,
as the comparison of the genotypes is the aim of the trial, whatever its
test. It is the natural method for a model of a pre-specified factorial
design.

``` r

cm <- createmodel(fitf, mechanistic = b1 + b2 ~ Genotype)
cm
#> Model building by createmodel(), method = "drop": backward elimination
#> Dropping the term with the largest likelihood ratio p-value above 0.05
#> Mechanistic terms, never dropped: b1 + b2 ~ Genotype
#> 
#> Path:
#>            Dropped Df    LR Pr(>LR) logLik   AIC   BIC  BICc
#>            <start>                  -12583 25213 25359 25305
#>  b1: Soil:Genotype  3 2.910    0.41 -12585 25210 25337 25290
#>  b2: Soil:Genotype  3 4.310    0.23 -12587 25208 25316 25277
#> 
#> The model after each step, fform:
#>   <start>            b1 + b2 ~ Soil*Genotype + Treatment
#>   b1: Soil:Genotype  list(b1 ~ Soil + Genotype + Treatment, b2 ~ Soil*Genotype + Treatment)
#>   b2: Soil:Genotype  b1 + b2 ~ Soil + Genotype + Treatment
#> 
#> Stopped: all p-values are at most p.drop = 0.05.
#> Final model: fform = b1 + b2 ~ Soil + Genotype + Treatment (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
```

The path gives, for each round, the term dropped with its likelihood
ratio test against the model of the round before, and the log-likelihood
and the criteria of the model after the round, with its `fform`. The
final model is `cm$fit`, and the
[`drop1()`](https://rdrr.io/r/stats/add1.html) table of each round is in
`cm$drop1`, the last one showing why the elimination stopped. The refits
of each round start from the estimates of the current model and run in
parallel under the `future` plan, as those of
[`drop1()`](https://rdrr.io/r/stats/add1.html); a refit that fails or
does not pass
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
is not considered in its round, so that no term is dropped on the
strength of an unreliable fit, and the printout lists it. As for
repeated [`drop1()`](https://rdrr.io/r/stats/add1.html) steps, the tests
and intervals of the final model are optimistic, since the remaining
terms survived a selection on the same data.

### Stepwise covariate modelling with `createmodel()`

When the design is in `fform` and other covariates may or may not act on
the curves, `method = "scm"` and `"scm+"` search the candidate relations
of `covariates` by stepwise covariate modelling. The forward search
adds, in each step, the relation with the smallest likelihood ratio
p-value against the current model, if it is below `p.forward` (0.01),
and the backward elimination then removes the added relations whose
p-value has risen above `p.backward` (0.001) once the others are in (the
thresholds of Svensson & Jonsson, 2022). The terms of `fform` are the
base model and are never removed, unless they are also among the
candidates. An interaction is tried only when it is listed and the terms
it contains are already in the model on its parameter. `"scm+"` adds the
adaptive scope reduction of SCM+: from the second forward step on, the
candidates not significant in an earlier step are set aside, and they
are tried again together once the search over the others ends, which
saves many refits for usually the same model. The relations of
`exploratory` are searched only after the others.

``` r

fitg <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 + b2 ~ 1 | Plant_ID,
              data = FabaHeights26)
sc <- createmodel(fitg, method = "scm+", covariates = b1 + b2 ~ Soil * Treatment)
sc
```

The path lists each step (`forward`, `retest` for a step that tried the
set-aside candidates again, or `backward`) with its test, and `sc$steps`
holds the table of every step. The relations were selected on the same
data, the added ones for their large effects, so their tests in the
final model are optimistic.

### COSSAC and SAMBA: building the model from the random effects

With random effects, the random effects themselves tell which covariates
may be missing: a covariate that acts on the asymptote shows up as a
correlation between the random effects of `b1` and the covariate.
`method = "cossac"` and `method = "samba"` use this to refit far fewer
models than SCM. Both draw the random effects from their conditional
distribution given the data (`nsamples` draws, averaged; 10 by default),
which takes no refit.

COSSAC (Ayral et al., 2021) alternates backward and forward steps and
tries the relations one at a time. The forward step tries the relations
not in the model, in the order of the p-values of their correlation (or
one-way ANOVA) with the random effects, only those below 0.3, and
accepts the first that passes the likelihood ratio test. The backward
step tries the relations in the model, in the order of their p-values in
a regression of the individual parameters, only those above 0.01, and
removes the first that fails it. The next iteration starts from the new
model with the other step, and a model on the path is not visited again.

SAMBA (Prague & Lavielle, 2022) selects, in each iteration and from the
draws alone, the covariates of each parameter (by a linear regression of
the drawn individual parameters on the candidates), the blocks of
correlated random effects (none in the first iteration, blocks of at
most k random effects in iteration k), and the residual error model
(fitted to the residuals of the drawn curves), all by BICc. The model
with the selected components is fitted once, and the search stops when
the selection gives the same model again, which is the result. The error
models are by default those of the paper: constant, proportional,
combined (a constant plus a proportional term) and exponential (the
lognormal family); `variances` replaces them with your own candidates,
e.g. `variances = list(varPower(), varIdent(form = ~ 1 | DAS))`, and the
correlation of the residuals is selected together with the variance
function, among uncorrelated residuals, the correlation of the starting
model and, by default, a continuous-time AR(1) within the individuals
(e.g. `corCAR1(form = ~ DAS | Plant_ID)`); `correlations` replaces the
last with your own candidates.

Both follow their papers. COSSAC accepts a relation at the likelihood
ratio thresholds of the paper and Monolix (added at p \< 0.05, removed
at p \> 0.01), and SAMBA selects by BICc, which penalises each
coefficient of a parameter with random effects by the log of the number
of individuals.

The draws cannot inform the relations on parameters without random
effects (here `b3`), so both methods leave them out, with a warning.
`followup = "scm+"` searches them by SCM+ from the model that COSSAC or
SAMBA identified. `verbose = TRUE` reports each step and the model
identified by COSSAC or SAMBA alone, which the result keeps in
`$identified`. The draws are random:
[`set.seed()`](https://rdrr.io/r/base/Random.html) makes the path
reproducible.

``` r

set.seed(1)
cc <- createmodel(fitg, method = "cossac", covariates = b1 + b2 ~ Soil * Treatment, verbose = TRUE)
cc$steps[["iteration 1"]]   # the relations tried, with their screening p-values
sa <- createmodel(fitg, method = "samba", covariates = ~ Soil * Treatment, followup = "scm+",
                  verbose = TRUE)
sa$identified               # the model of SAMBA alone, before SCM+ on b3
```

The methods need not agree: they search different paths, and SAMBA also
changes the structure of the random effects and of the residuals.
Compare the final models by
[`anova()`](https://rdrr.io/r/stats/anova.html) or
[`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
before choosing.

### Comparing the levels of a factor

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares a parameter between the levels of the covariates of `fform`:
all the pairs with `contrasts = "tukey"`, with Tukey’s single-step
adjustment for the number of pairs, within each group of `by` (each a
family of its own for the adjustment), and with the curves first
averaged over the covariates of `average` with equal weights, as the
marginal means of emmeans. `cld = TRUE` adds a compact letter display
(Piepho, 2004): the estimates of the curves, here the asymptotes of the
genotypes on each soil averaged over the irrigations, with letters such
that two genotypes share a letter when their difference is not
significant at the level `1 - level`, by the same p-values, and with “a”
for the largest asymptote. It needs all the pairs, so
`contrasts = "tukey"` is its default:

``` r

partest(fitf, parm = "b1", by = "Soil", average = "Treatment", cld = TRUE)
#> Marginal means of b1 (asymptote), averaged over Treatment with equal weights, with a compact letter display:
#> 
#> Soil = Loamy:
#>  curve            mean   SE lower.CL upper.CL group
#>  Genotype=Lynx    73.1 1.53     70.1     76.1     b
#>  Genotype=Melodie 80.7 1.53     77.7     83.7    a 
#>  Genotype=Navarra 82.5 1.53     79.5     85.5    a 
#>  Genotype=Stella  77.9 1.53     74.9     80.8    ab
#> 
#> Soil = Sandy:
#>  curve            mean   SE lower.CL upper.CL group
#>  Genotype=Lynx    57.7 1.53     54.7     60.7     b
#>  Genotype=Melodie 60.2 1.53     57.2     63.2    ab
#>  Genotype=Navarra 65.1 1.53     62.1     68.1    a 
#>  Genotype=Stella  59.7 1.53     56.7     62.6    ab
#> 
#> Confidence limits of the means: unadjusted, 0.95.
#> Curves sharing a letter do not differ significantly at the 0.05 level (single-step (Tukey) method for 6 comparisons per group).
#> 
#> Pairwise differences of b1 (asymptote):
#> 
#> Soil = Loamy:
#>  contrast                            estimate   SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx        7.64 2.16   3.536    2.082   13.203
#>  Genotype=Navarra - Genotype=Lynx        9.38 2.16   4.338    3.819   14.942
#>  Genotype=Stella - Genotype=Lynx         4.77 2.16   2.205   -0.793   10.327
#>  Genotype=Navarra - Genotype=Melodie     1.74 2.16   0.804   -3.823    7.298
#>  Genotype=Stella - Genotype=Melodie     -2.88 2.16  -1.331   -8.435    2.683
#>  Genotype=Stella - Genotype=Navarra     -4.61 2.16  -2.134  -10.173    0.947
#>  p.value
#>   0.0023
#>   0.0001
#>   0.1219
#>   0.8532
#>   0.5428
#>   0.1431
#> 
#> Soil = Sandy:
#>  contrast                            estimate   SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx       2.496 2.16   1.157   -3.061   8.0540
#>  Genotype=Navarra - Genotype=Lynx       7.393 2.16   3.425    1.833  12.9534
#>  Genotype=Stella - Genotype=Lynx        1.925 2.16   0.892   -3.632   7.4825
#>  Genotype=Navarra - Genotype=Melodie    4.897 2.16   2.269   -0.662  10.4555
#>  Genotype=Stella - Genotype=Melodie    -0.571 2.16  -0.265   -6.127   4.9846
#>  Genotype=Stella - Genotype=Navarra    -5.468 2.16  -2.534  -11.027   0.0902
#>  p.value
#>   0.6529
#>   0.0036
#>   0.8098
#>   0.1049
#>   0.9935
#>   0.0559
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Tukey) method for 6 comparisons per group.
#> P value adjustment: single-step (Tukey) method for 6 tests per group.
```

The letters are made within each family of the adjustment: each group of
`by`, each parameter of `parm`, and each level, quantity or interval of
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).
With the single-step adjustment two curves share a letter exactly when
the simultaneous confidence interval of their difference covers 0; with
`adjust = "none"` they come from unadjusted p-values, and a note says
so. Letters invite reading “not significantly different” as “equal”: a
genotype with a large standard error can share letters with genotypes
that differ much, and the letters need not be transitive, as a genotype
with “ab” does not differ significantly from those with “a” nor from
those with “b”, although these differ from each other. The differences
and their intervals below the letters say how large the differences may
be. The means with their letters are in `attr(p, "means")` of the result
`p`, whose table is still the comparisons, and
[`toLatex()`](https://rdrr.io/r/utils/toLatex.html) writes both in one
LaTeX table.

The curves compared are every combination of the levels of the
covariates of the parameter. `subset` selects among them by a logical
expression in the covariates, as
[`subset()`](https://rdrr.io/r/base/subset.html) of base R, instead of
writing them out in `newdata`; the selection is made before `average`.
Here the genotypes Lynx and Stella, on each soil, averaged over the
irrigations:

``` r

partest(fitf, parm = "b1", by = "Soil", average = "Treatment", subset = Genotype %in% c("Lynx", "Stella"))
#> Marginal means of b1 (asymptote), averaged over Treatment with equal weights:
#> 
#>  curve                      mean   SE lower.CL upper.CL
#>  Soil=Loamy,Genotype=Lynx   73.1 1.53     70.1     76.1
#>  Soil=Sandy,Genotype=Lynx   57.7 1.53     54.7     60.7
#>  Soil=Loamy,Genotype=Stella 77.9 1.53     74.9     80.8
#>  Soil=Sandy,Genotype=Stella 59.7 1.53     56.7     62.6
#> 
#> Confidence limits of the means: unadjusted, 0.95.
#> 
#> Differences to the reference of b1 (asymptote):
#> 
#> Soil = Loamy:
#> Reference: Genotype=Lynx (estimate 73.09, 95% CI 70.09 to 76.08)
#>  contrast                        estimate   SE z.ratio lower.CL upper.CL
#>  Genotype=Stella - Genotype=Lynx     4.77 2.16    2.21    0.503     9.03
#>  p.value
#>   0.0282
#> 
#> Soil = Sandy:
#> Reference: Genotype=Lynx (estimate 57.73, 95% CI 54.74 to 60.72)
#>  contrast                        estimate   SE z.ratio lower.CL upper.CL
#>  Genotype=Stella - Genotype=Lynx     1.93 2.16   0.892    -2.33     6.18
#>  p.value
#>   0.3740
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 1 comparisons per group.
#> P value adjustment: single-step (Dunnett) method for 1 tests per group.
```

### Interaction contrasts

Whether a genotype responds to the soil differently from the others is a
question about an interaction. With `interaction = TRUE`,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
computes the contrasts of the curves within each group of `by`, as
above, and then compares each of them between the groups: each group
minus the first. With `contrasts = "rest"` and every genotype as a
reference, `ref = as.list(1:4)`, each row is a genotype’s difference
from the mean of the other genotypes on sandy soil minus that on loamy
soil, averaged over the irrigations. A row far from zero marks a
genotype whose asymptote depends on the soil differently from the
others. An unnamed list in `ref` gives several references, whose
contrasts form one family for the adjustment, here the four genotypes:

``` r

partest(fitf, parm = "b1", contrasts = "rest", ref = as.list(1:4), by = "Soil", average = "Treatment",
        interaction = TRUE)
#> Interaction contrasts: the reference minus the mean of the other curves, compared between the groups of Soil of b1 (asymptote):
#> 
#>  contrast                                              estimate   SE z.ratio
#>  (Genotype=Lynx - rest) x (Soil=Sandy - Soil=Loamy)       3.325 2.49   1.333
#>  (Genotype=Melodie - rest) x (Soil=Sandy - Soil=Loamy)   -3.537 2.49  -1.418
#>  (Genotype=Navarra - rest) x (Soil=Sandy - Soil=Loamy)    0.676 2.49   0.271
#>  (Genotype=Stella - rest) x (Soil=Sandy - Soil=Loamy)    -0.464 2.49  -0.186
#>  lower.CL upper.CL p.value
#>     -2.83     9.48  0.4932
#>     -9.69     2.62  0.4385
#>     -5.48     6.83  0.9917
#>     -6.62     5.69  0.9972
#> 
#> rest: the mean of the other curves, with equal weights.
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step method for 4 comparisons.
#> P value adjustment: single-step method for 4 tests.
```

With the default Dunnett contrasts, the interaction contrasts against
the first genotype are the interaction coefficients
`b1:SoilSandy:Genotype...` of `summary(fitf)`, and the contrasts against
the other genotypes are combinations of them that the summary does not
show. For a model without an interaction of the two covariates on the
parameter, the interaction contrasts are all zero. The likelihood ratio
test of the interaction by
[`anova()`](https://rdrr.io/r/stats/anova.html) or
[`drop1()`](https://rdrr.io/r/stats/add1.html) tests all the genotypes
together; the Wald tests here say which genotypes stand out.

### Sandwich standard errors

The standard errors of
[`summary()`](https://rdrr.io/r/base/summary.html) come from the inverse
Hessian of the likelihood, and are correct when the model is: its random
effects, variance function and correlation structure.
[`setvcov()`](https://emilskindersoe.github.io/gcTMB/reference/setvcov.md)
returns the fit with the sandwich (cluster-robust) covariance instead,
from the scores of independent clusters, by default the groups of the
random effects, here the plots. It remains approximately valid when the
variance or the correlation within the plots is misspecified, as long as
the mean curve is right, but it is more variable and too small with few
clusters. All Wald standard errors, tests and intervals of the returned
fit use it, from [`summary()`](https://rdrr.io/r/base/summary.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) to
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
while the likelihood ratio tests and profile intervals are unchanged:

``` r

fitres <- setvcov(fitre)
cbind(model = sqrt(diag(vcov(fitre))), sandwich = sqrt(diag(vcov(fitres))))[1:4, ]
#>                      model   sandwich
#> b1:(Intercept) 1.117374082 1.34026613
#> b1:Dmean       0.064642571 0.06813807
#> b2:(Intercept) 0.009514311 0.01634832
#> b3:(Intercept) 0.060407852 0.13574484
```

The sandwich standard errors are larger here, most of all for the shape
$`b_3`$; similar standard errors would support the model’s variance and
correlation structure. `setvcov(fitres, "model")` gives the model-based
covariance back.

### Testing the random effects

The random effects are tested in the same way, by likelihood ratio tests
of the models with and without them: here without random effects, with a
random asymptote, and with random asymptotes and rates. Some of these
fits need `control = list(restart = TRUE)` to converge (see the overview
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md)).

``` r

fitre1 <- refit(fitre, rform = b1 ~ 1 | Plot, control = list(restart = TRUE))
anova(fitdm, fitre1, fitre)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar    AIC    BIC  logLik deviance      LR Df   Pr(>LR)    
#> fitdm     5 7052.0 7079.1 -3521.0   7042.0                         
#> fitre1    6 5435.6 5468.2 -2711.8   5423.6 1618.38  1 < 2.2e-16 ***
#> fitre     8 5098.3 5141.7 -2541.2   5082.3  341.31  2 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Under the smaller model, a standard deviation of the random effects is
zero, on the boundary of its range, so the chi-square distribution of
the likelihood ratio statistic is conservative: for a single standard
deviation, the p-value is about twice the correct one. Both random
effects are needed here anyway. `test = "boot"` gives a parametric
bootstrap likelihood ratio test, which simulates from the smaller model
and does not rely on the chi-square distribution; it fits both models to
each simulation and takes several minutes:

``` r

anova(fitre1, fitre, test = "boot", nsim = 100, seed = 1)
```

The random effects of `b1 + b2 ~ 1 | Plot` are correlated, and those of
`b1 + b2 ~ 1 || Plot` independent; the likelihood ratio test of the two
tests their correlation:

``` r

fitred <- refit(fitre, rform = b1 + b2 ~ 1 || Plot, control = list(restart = TRUE))
anova(fitred, fitre)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar    AIC    BIC  logLik deviance     LR Df   Pr(>LR)    
#> fitred    7 5145.5 5183.4 -2565.7   5131.5                        
#> fitre     8 5098.3 5141.7 -2541.2   5082.3 49.134  1 2.391e-12 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
VarCorr(fitre)
#> $Plot
#>            b1           b2
#> b1 18.5670899 -0.192100145
#> b2 -0.1921001  0.002467335
#> attr(,"stddev")
#>         b1         b2 
#> 4.30895462 0.04967227 
#> attr(,"correlation")
#>           b1        b2
#> b1  1.000000 -0.897515
#> b2 -0.897515  1.000000
#> attr(,"cv")
#>        b1        b2 
#> 0.2809419 0.3587905 
#> 
#> attr(,"sc")
#> [1] 0.9867602
```

The Korf curve, $`h = 1.3 + b_1 \exp(b_2/((1 - b_3) d^{b_3 - 1}))`$
(Kuželka and Marušák, 2015), with the same fixed and random effects, is
an alternative height-diameter model, as flexible as Chapman-Richards
through its shape $`b_3`$. The shape must be larger than 1, and its
default link log$`(b_3 - 1)`$ keeps it there, while the coefficient
$`b_2`$ has the log link, so that its random effects act on log $`b_2`$;
on these data it is pulled towards 1, where the curve becomes a power
curve without an asymptote. The Chapman-Richards and Korf models are not
nested, and are compared by their AIC:

``` r

fitk <- refit(fitre, model = "korf", control = list(restart = TRUE))
AIC(fitre, fitk)
#>       df      AIC
#> fitre  8 5098.322
#> fitk   8 5134.859
```

### Starting values

[`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
computes starting values from the data (see
[`?gcTMBstart`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)):
the curve fitted to the mean responses, the coefficients of the
covariates of `fform` from the same fit within each combination of the
covariates, and the variances of the random effects from a fit of each
group around that curve. `start` gives other values: a vector of the
coefficients, or a list with also the covariance matrices of the random
effects (`VarCorr`) and the residual standard deviation (`sigma`).
[`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
with `startfrom = "fit"` starts from the estimates of the fit it refits,
where they carry over: here the coefficients, the residual standard
deviation and the variance of the random asymptote of `fitre1`, while
the variance of the random rate and its correlation with the asymptote
start from the data. The call of the new fit shows the starting values
used:

``` r

fitre2 <- refit(fitre1, rform = b1 + b2 ~ 1 | Plot, startfrom = "fit")
fitre2$call$start$VarCorr
#> $Plot
#>          [,1] [,2]
#> [1,] 9.535271   NA
#> [2,]       NA   NA
c(logLik(fitre2), logLik(fitre))
#> [1] -2549.320 -2541.161
```

Both fits converge, but to different maxima: the refit from the
estimates of `fitre1` stops at a local maximum of the likelihood, below
that of `fitre`, whose starting values come from the data. A refit from
the estimates is often quicker and usually lands at the same maximum,
but not always; fits of the same model from different starting values,
here `fitre` and `fitre2`, are a simple check that the maximum is the
global one.

### Plotting the curves

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
`type = "curves"` draws the curve of each plot, the population curves
and their growth rates;
[`predict()`](https://rdrr.io/r/stats/predict.html) gives the population
curves with confidence intervals, here for plots with small, medium and
large trees:

``` r

p <- plot(fitre, type = "curves", xgrid = seq(0, 52, by = 0.2), draw = FALSE)
p$curves_plot + labs(x = "Diameter at breast height (cm)", colour = "Mean diameter\nof the plot (cm)",
                title = "Curve of each plot (thin) and population curves (thick)",
                subtitle = "Population curves at the 10%, 50% and 90% quantiles of the mean diameter")
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-20-1.png)

``` r

nd <- expand.grid(DBH = seq(0, 52, by = 0.2), Dmean = c(10, 20, 30))
nd <- cbind(nd, predict(fitre, newdata = nd, random = FALSE, interval = "confidence"))
ggplot(PineHeightDiameter, aes(x = DBH, y = Height)) +
  geom_point(colour = "grey80", size = 0.6) +
  geom_ribbon(data = nd, aes(x = DBH, ymin = lwr, ymax = upr, group = Dmean, fill = Dmean), inherit.aes = FALSE, alpha = 0.3) +
  geom_line(data = nd, aes(y = fit, group = Dmean, colour = Dmean), linewidth = 1) +
  scale_colour_gcTMB(discrete = FALSE, breaks = c(10, 20, 30), aesthetics = c("colour", "fill"), guide = "legend") +
  labs(x = "Diameter at breast height (cm)", y = "Height (m)", colour = "Mean diameter\nof the plot (cm)",
       fill = "Mean diameter\nof the plot (cm)", title = "Population curves with 95% confidence intervals",
       subtitle = "Trees of the same diameter are taller in plots of larger trees") +
  theme_gcTMB()
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-21-1.png)

### Nested random effects: the curves of each level

With nested grouping factors, e.g. the plants of `FabaHeights26` within
their plots, `rform = b1 ~ 1 | Plot_ID/Plant_ID` gives a random
asymptote of each plot and of each plant within its plot. `random` of
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) then chooses
the level of the curves, as `level` of nlme: `FALSE` for the population
curves, `"Plot_ID"` for the curve of each plot, and
`c("Plot_ID", "Plant_ID")` (the same as `TRUE`) for the curve of each
plant. A random effect term is used when all its grouping factors are
named, so the plant term needs the plot as well.

``` r

fitn <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 ~ 1 | Plot_ID/Plant_ID,
              data = FabaHeights26)
VarCorr(fitn)
#> $`Plant_ID:Plot_ID`
#>          b1
#> b1 42.59431
#> attr(,"stddev")
#>       b1 
#> 6.526432 
#> attr(,"correlation")
#>    b1
#> b1  1
#> attr(,"cv")
#>         b1 
#> 0.09376634 
#> 
#> $Plot_ID
#>          b1
#> b1 150.0002
#> attr(,"stddev")
#>       b1 
#> 12.24746 
#> attr(,"correlation")
#>    b1
#> b1  1
#> attr(,"cv")
#>        b1 
#> 0.1759613 
#> 
#> attr(,"sc")
#> [1] 4.765855
nd <- data.frame(Genotype = "Melodie", Plot_ID = 1, Plant_ID = c("1_1", "1_2", "1_3"), DAS = 80)
cbind(nd, population = predict(fitn, newdata = nd, random = FALSE),
      plot = predict(fitn, newdata = nd, random = "Plot_ID"),
      plant = predict(fitn, newdata = nd, random = c("Plot_ID", "Plant_ID")))
#>   Genotype Plot_ID Plant_ID DAS population     plot    plant
#> 1  Melodie       1      1_1  80   66.42528 71.13222 72.01444
#> 2  Melodie       1      1_2  80   66.42528 71.13222 77.33109
#> 3  Melodie       1      1_3  80   66.42528 71.13222 70.35621
```

The plants of plot 1 share its curve, which lies above the population
curve, and each plant departs from it by its own random effect.
`plot(fitn, type = "curves", random = "Plot_ID")` draws the curve of
each plot instead of each plant.

### A numeric covariate with a spline

A covariate measured on a scale, like the treatment levels 0.1 to 0.8 of
`FabaHeights25` (see
[`?FabaHeights25`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights25.md)),
can act on a parameter as a number, in a straight line or a smooth curve
such as a natural spline [`ns()`](https://rdrr.io/r/splines/ns.html) of
the package splines in `fform`, or as a factor, with a free value for
each level. The treatment is a factor, so `as.numeric(as.character())`
gives its values ([`as.numeric()`](https://rdrr.io/r/base/numeric.html)
alone would give the codes 1 to 5 of the levels). The factor fits every
level freely, so the likelihood ratio test of the straight line against
it is a test of lack of fit, and the spline lies between the two:

``` r

library(splines)
fitlin <- gcTMB(Height ~ DAS, fform = b1 ~ as.numeric(as.character(Treatment)),
                rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights25)
fitns <- refit(fitlin, fform = b1 ~ ns(as.numeric(as.character(Treatment)), df = 3))
fitfac <- refit(fitlin, fform = b1 ~ Treatment)
anova(fitlin, fitns, fitfac)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar    AIC    BIC  logLik deviance     LR Df Pr(>LR)
#> fitlin    8 1038.6 1065.0 -511.29   1022.6                  
#> fitns    10 1039.2 1072.2 -509.61   1019.2 3.3643  2  0.1860
#> fitfac   11 1040.9 1077.2 -509.46   1018.9 0.3061  1  0.5801
anova(fitlin, fitfac)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar    AIC    BIC  logLik deviance     LR Df Pr(>LR)
#> fitlin    8 1038.6 1065.0 -511.29   1022.6                  
#> fitfac   11 1040.9 1077.2 -509.46   1018.9 3.6705  3  0.2993
```

Neither the curvature of the spline nor the free levels of the factor
improve on the straight line, which has the smallest AIC: the data
support an asymptote that increases linearly with the treatment.
[`predict()`](https://rdrr.io/r/stats/predict.html) with
`type = "parameters"` gives the asymptote at any treatment level, also
between the levels of the experiment, with its confidence interval. The
spline, drawn here, follows the asymptotes of the factor model, the
points, which are the average asymptotes of the plants of each level;
its wide band shows how loosely five levels fix its shape:

``` r

nd <- data.frame(Treatment = seq(0.1, 0.8, by = 0.01))
pb1 <- subset(predict(fitns, newdata = nd, type = "parameters", interval = "confidence",
                      random = FALSE), parameter == "b1")
levs <- data.frame(Treatment = levels(FabaHeights25$Treatment))
pfac <- subset(predict(fitfac, newdata = levs, type = "parameters", interval = "confidence",
                       random = FALSE), parameter == "b1")
pfac$Treatment <- as.numeric(levs$Treatment)
ggplot(cbind(nd, pb1), aes(x = Treatment, y = fit)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = gcTMBpalette(1), alpha = 0.2) +
  geom_line(colour = gcTMBpalette(1), linewidth = 1) +
  geom_pointrange(data = pfac, aes(ymin = lwr, ymax = upr)) +
  labs(x = "Treatment", y = expression(paste("Asymptote ", b[1]))) +
  theme_gcTMB()
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-24-1.png)

## Non-normal responses

The `family` argument gives the distribution of the response:
“gaussian”, “lognormal”, “poisson”, “nbinom2”, “nbinom1”, “binomial”,
“betabinomial” or “beta”. The pods of `FabaCounts23` (see
[`?FabaCounts23`](https://emilskindersoe.github.io/gcTMB/reference/FabaCounts23.md))
are zero at the first counts, so the threshold $`b_4`$, the time of the
first pods, is identified by the zero counts and estimated. A Poisson
model with an asymptote and a time of the maximum growth rate for each
genotype, and a random asymptote for each plant:

``` r

fitp <- gcTMB(Pods ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 ~ 1 | Tube_ID, data = FabaCounts23,
              family = "poisson", fix = c(b4 = FALSE))
#> Warning: the optimiser did not converge: false convergence (8): the optimiser
#> could not make further progress although the gradient is not close to zero,
#> often from a likelihood that is very flat in some direction or not smooth; the
#> fit may still be at the maximum; see the section "Messages of the optimiser" of
#> ?converged. Fix: control=list(restart=TRUE) shows whether the fit is at the
#> maximum all the same; otherwise try other starting values (start, or a grid
#> search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large
#> scale, covariates on similar scales, or a simpler model (see the weakest
#> direction in summary(fit)).
summary(fitp)
#> Call:
#> gcTMB(form = Pods ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 ~ 
#>     1 | Tube_ID, data = FabaCounts23, fix = c(b4 = FALSE), family = "poisson")
#> 
#> Model:  logistic, truncated at the threshold b4
#> Family: poisson, identity link for all parameters
#> 
#> Number of observations: 263, groups: Tube_ID 22
#> Log-likelihood: -353.6 (df = 15), AIC: 737.1, BIC: 790.7
#> 
#> Coefficients:
#>                    Estimate Std. Error  z value Pr(>|z|)    
#> b1:(Intercept)     14.59960    2.32393    6.282 3.34e-10 ***
#> b1:GenotypeCapri   -3.40197    2.97431   -1.144  0.25271    
#> b1:GenotypeILB938  -5.47869    2.95747   -1.852  0.06396 .  
#> b1:GenotypeLynx     4.98202    3.23315    1.541  0.12334    
#> b1:GenotypeMelodie 10.69765    3.67623    2.910  0.00361 ** 
#> b1:GenotypeNavara   3.17985    3.18562    0.998  0.31819    
#> ------------------------------------------------------------
#> b2:(Intercept)     70.05333    0.46892  149.393  < 2e-16 ***
#> b2:GenotypeCapri   -0.85040    0.64045   -1.328  0.18424    
#> b2:GenotypeILB938  -1.00839    0.70238   -1.436  0.15110    
#> b2:GenotypeLynx     2.74386    0.55116    4.978 6.41e-07 ***
#> b2:GenotypeMelodie  3.24425    0.55154    5.882 4.05e-09 ***
#> b2:GenotypeNavara   2.60055    0.55842    4.657 3.21e-06 ***
#> ------------------------------------------------------------
#> b3:(Intercept)      1.33894    0.14940    8.962  < 2e-16 ***
#> ------------------------------------------------------------
#> b4:(Intercept)     65.00000    0.02389 2720.329  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> Unadjusted Wald tests; tests of the differences between curves adjusted for their number: partest().
#> 
#> Random effects:
#>  Groups  Name Std.Dev.
#>  Tube_ID b1   3.36    
#> 
#> Optimiser: false convergence (8), maximum absolute gradient 0.27
#> Warning: the optimiser did not converge: false convergence (8).
#> Fix: control=list(restart=TRUE) shows whether the fit is at the maximum all the same; otherwise try other starting values (start, or a grid search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large scale, covariates on similar scales, or a simpler model (see the weakest direction in summary(fit)).
#> The Hessian passed, but its weakest direction (eigenvalue 0.043 of the Hessian scaled to a unit diagonal) is the likeliest cause of the message of the optimiser:
#>   b2:(Intercept) (+0.61), b1:(Intercept) (+0.39), b2:GenotypeMelodie (-0.30), b2:GenotypeLynx (-0.30), b2:GenotypeNavara (-0.29), b2:GenotypeCapri (-0.20)
genotypes <- data.frame(Genotype = sort(unique(FabaCounts23$Genotype)))
cbind(genotypes, predict(fitp, newdata = genotypes, type = "parameters", random = FALSE))
#>   Genotype        b1       b2       b3 b4
#> 1   Aurora 14.599599 70.05333 1.338936 65
#> 2    Capri 11.197633 69.20292 1.338936 65
#> 3   ILB938  9.120908 69.04494 1.338936 65
#> 4     Lynx 19.581618 72.79718 1.338936 65
#> 5  Melodie 25.297251 73.29758 1.338936 65
#> 6   Navara 17.779444 72.65387 1.338936 65
```

All the counts with the fitted curve of each plant, with its predicted
random asymptote:

``` r

days <- seq(61, 79, by = 0.05)
ndp <- merge(unique(FabaCounts23[, c("Tube_ID", "Genotype")]), data.frame(DAS = days))
ndp$fit <- predict(fitp, newdata = ndp)
ggplot(FabaCounts23, aes(x = DAS, y = Pods, colour = Genotype)) +
  geom_point() +
  geom_line(data = ndp, aes(y = fit, group = Tube_ID)) +
  scale_colour_gcTMB() +
  labs(x = "Days after sowing", y = "Number of pods", colour = "Genotype") +
  theme_gcTMB()
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-26-1.png)

By genotype, the curves of the plants together with the population
curves of the genotypes (`random = FALSE`), the fixed effects, with 95%
confidence intervals. For Poisson models, the confidence intervals of
the mean are computed on the log scale, so that they stay positive.

``` r

# the population curve of each genotype
ndg <- merge(genotypes, data.frame(DAS = days))
ndg <- cbind(ndg, predict(fitp, newdata = ndg, random = FALSE, interval = "confidence"))
ggplot(FabaCounts23, aes(x = DAS, y = Pods)) +
  geom_ribbon(data = ndg, aes(x = DAS, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = gcTMBpalette(1), alpha = 0.2) +
  geom_line(data = ndp, aes(y = fit, group = Tube_ID), colour = "grey50") +
  geom_line(data = ndg, aes(y = fit), colour = gcTMBpalette(1), linewidth = 1) +
  geom_point(alpha = 0.6) +
  facet_wrap(~ Genotype) +
  labs(x = "Days after sowing", y = "Number of pods") +
  theme_gcTMB()
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-27-1.png)

The estimated threshold improves the fit over the default threshold at
sowing:

``` r

fitp0 <- gcTMB(Pods ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 ~ 1 | Tube_ID, data = FabaCounts23,
               family = "poisson")
AIC(fitp0, fitp)
#>       df      AIC
#> fitp0 14 745.3067
#> fitp  15 737.1423
```

### Checking a count model

For count data the Pearson residuals are not normal, even for a correct
model. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
therefore uses randomised quantile residuals by default (Dunn and Smyth,
1996). Each residual is the fitted distribution function at the
observation, $`F(y)`$, mapped to the normal scale with $`\Phi^{-1}`$.
For counts, $`F`$ jumps at each integer, so a value is drawn uniformly
between $`F(y - 1)`$ and $`F(y)`$. Under the model the residuals are
standard normal, so the QQ plot is compared with the identity line. The
draws are random, and `seed` makes the plots reproducible.

``` r

plot(fitp, seed = 1)
```

![](fixed-random-effects_files/figure-html/unnamed-chunk-29-1.png)

The observation with the largest residual is labelled by its individual,
here its tube; `outliers` sets how many are labelled, and
`outliers = TRUE` labels those that a Bonferroni outlier test flags:
residuals beyond the $`1 - 0.05/(2n)`$ quantile of the standard normal
distribution for $`n`$ observations (of the $`t`$ distribution for the
gaussian and lognormal families, whose residual scale is estimated). The
QQ plots of the predicted random effects, `type = "validation2"`, label
the levels with the largest random effects in the same way.

The simulations of [`simulate()`](https://rdrr.io/r/stats/simulate.html)
can also be used for simulation-based residuals, for example with the
package DHARMa (Hartig, 2026) and its function `createDHARMa()`. With
`re = "fitted"`, the simulations are conditional on the predicted random
effects, like the residuals of
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), and the
simulation-based residuals are then essentially the same as the quantile
residuals. With `re = "new"` (the default), new random effects are drawn
for each simulation, and `re = "none"` simulates around the population
curve.

## References

Delattre, M., Lavielle, M. and Poursat, M.-A. (2014). A note on BIC in
mixed-effects models. *Electronic Journal of Statistics* 8, 456–475.

Dunn, P.K. and Smyth, G.K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics* 5, 236–244.
<doi:10.1080/10618600.1996.10474708>.

Hartig, F. (2026). *DHARMa: Residual Diagnostics for Hierarchical
(Multi-Level / Mixed) Regression Models*. R package version 0.5.1,
<doi:10.32614/CRAN.package.DHARMa>.

Kuželka, K. and Marušák, R. (2015). KORFit: An efficient growth function
fitting tool. *Computers and Electronics in Agriculture* 116, 187–190.
<doi:10.1016/j.compag.2015.07.001>.

Piepho, H.-P. (2004). An algorithm for a letter-based representation of
all-pairwise comparisons. *Journal of Computational and Graphical
Statistics* 13, 456–466. <doi:10.1198/1061860043515>.

Richards, F.J. (1959). A flexible growth function for empirical use.
*Journal of Experimental Botany* 10, 290–300.
