# gcTMB: an overview

The package gcTMB fits growth curves over time by maximum likelihood
with the Template Model Builder (TMB). The curves can depend on
covariates, have random effects for repeated measurements of the same
individuals, and have autocorrelated or heteroscedastic residuals, and
the response can follow a range of distributions. This overview shows
most of the features in one document, with short examples; six vignettes
go into each topic in depth:

1.  *Growth models and their parameters*
    ([`vignette("growth-models")`](https://emilskindersoe.github.io/gcTMB/articles/growth-models.md)):
    the formulas of the growth models, the meaning of their parameters,
    inflection points and maximum growth rates, fitting and comparing
    the models, confidence intervals and simple treatment effects;
2.  *Fixed and random effects*
    ([`vignette("fixed-random-effects")`](https://emilskindersoe.github.io/gcTMB/articles/fixed-random-effects.md)):
    covariates and random effects of the parameters, likelihood ratio
    and F-tests of their inclusion, and count data;
3.  *Timing and maximum growth rates*
    ([`vignette("timing-rates")`](https://emilskindersoe.github.io/gcTMB/articles/timing-rates.md)):
    [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
    [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
    and
    [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
    with treatment and genotype effects, the maximum growth rate as a
    parameter, and pairwise comparisons;
4.  *Correlation structures*
    ([`vignette("correlation")`](https://emilskindersoe.github.io/gcTMB/articles/correlation.md)):
    temporal correlation of the residuals within individuals over time,
    and spatial correlation between neighbouring trees, with a nugget
    for measurement error;
5.  *Variance functions*
    ([`vignette("variance")`](https://emilskindersoe.github.io/gcTMB/articles/variance.md)):
    a variance for each stratum, or a power, exponential or polynomial
    of the fitted curve, its growth rate or a covariate, products of
    these, and how variance functions trade off against random effects
    and autocorrelation;
6.  *Simulation*
    ([`vignette("simulation")`](https://emilskindersoe.github.io/gcTMB/articles/simulation.md)):
    simulation studies, including the recovery of the autocorrelation
    parameter and of a variance function;
7.  *Building a model: SCM and SAMBA*
    ([`vignette("model-building")`](https://emilskindersoe.github.io/gcTMB/articles/model-building.md)):
    automatic model building with
    [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md),
    by stepwise covariate modelling for a model with fixed effects and
    by SAMBA for a mixed model.

## Growth models

The growth models are curves $`f(t)`$ that increase from 0, or from the
intercept $`b_4`$ for the Chapman-Richards and Korf curves, towards the
asymptote $`b_1`$. The logistic, Gompertz, Hill, Weibull, beta, normal
and gamma curves are sigmoid growth curves, often used in agronomy and
ecology; the Chapman-Richards and Korf curves are height-diameter
models, common in forestry; and the Preece-Baines curve is a model of
human growth in height. The explanatory variable $`t`$ is usually time,
but can be any variable along which the response grows towards an
asymptote, e.g. the diameter of trees in a height-diameter model:

| Model | $`f(t)`$ | $`b_2`$ | $`b_3`$ |
|:---|:---|:---|:---|
| logistic | $`b_1 / (1 + \exp(-(t - b_2)/b_3))`$ | inflection point, half the asymptote | scale |
| gompertz | $`b_1 \exp(-\exp(-(t - b_2)/b_3))`$ | inflection point | scale |
| hill | $`b_1 / (1 + (b_2/t)^{b_3})`$ | half the asymptote | slope on the log time axis |
| weibull | $`b_1 (1 - \exp(-\frac{b_3 - 1}{b_3} (t/b_2)^{b_3}))`$ | inflection point | shape |
| beta | $`b_1 (1 + \frac{b_3 - t}{b_3 - b_2}) (\frac{t - b_4}{b_3 - b_4})^{(b_3 - b_4)/(b_3 - b_2)}`$, zero again at $`2 b_3 - b_2`$ | inflection point | end of growth |
| beta_capped | the same up to $`b_3`$, and $`b_1`$ from $`b_3`$ on | inflection point | end of growth |
| normal | $`b_1 \Phi((t - b_2)/b_3)`$ | inflection point, half the asymptote | scale |
| gamma | $`b_1 F_\Gamma(t;\ b_3, b_2/(b_3 - 1))`$ | inflection point | shape |
| chapmanrichards | $`b_4 + b_1 (1 - \exp(-b_2 t))^{b_3}`$ | rate | shape |
| korf | $`b_4 + b_1 \exp(b_2/((1 - b_3) t^{b_3 - 1}))`$ | coefficient, $`> 0`$ | shape, $`> 1`$ |
| preecebaines | $`b_1 - \frac{2 (b_1 - b_3)}{\exp(b_4 (t - b_2)) + \exp(b_5 (t - b_2))}`$ | middle of puberty | height at $`b_2`$ |
| linear | $`b_1 t + b_2`$ | intercept | not used |

The threshold $`b_4`$ and the asymmetry $`b_5`$, the links of the
parameters, and the inflection points and maximum growth rates of the
models are described in the vignette *Growth models and their
parameters*.

## Exploring the data

The examples use the faba bean heights of `FabaHeights26` (see
[`?FabaHeights26`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights26.md)).
[`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
shows the observed curves before any model is fitted: as an app that
steps through the plants one at a time (`output = "html"`, the default),
or as graphs of all the plants and their growth rates between
measurements (`output = "jpeg"`). There, `rows` and `cols` split the
graphs into panels by covariates, and `means = TRUE` adds the mean curve
of each genotype, while the plants of the steepest increase and decrease
between two measurements, here a likely wrong measurement, are drawn in
red:

``` r

library(gcTMB)
library(ggplot2)
viewcurves(FabaHeights26, x = DAS, y = Height, id = Plant_ID, covariates = Genotype,
           rows = Treatment, cols = Soil, means = TRUE, output = "jpeg")
#> Largest increase between successive observations: Plant_ID 39_4 (growth rate 6.38 from DAS 90 to 98)
#> Largest decrease between successive observations: Plant_ID 46_5 (growth rate -7.86 from DAS 83 to 90)
```

![](gcTMB_files/figure-html/unnamed-chunk-1-1.png)

With several `id` columns, the app can also step through whole plots:
“Step through” switches between the plants and the plots, and a plot
shows all its plants together, each still a curve of its own:

``` r

viewcurves(FabaHeights26, x = DAS, y = Height, id = c(Plot_ID, Plant_ID),
           covariates = c(Genotype, Treatment, Soil), colour = Genotype)
```

## Fitting a growth curve

[`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
takes the response and the time in the formula and the growth model in
`model`; starting values are found automatically
([`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)).

``` r

fit <- gcTMB(Height ~ DAS, data = FabaHeights26, model = "logistic")
summary(fit)
#> Call:
#> gcTMB(form = Height ~ DAS, data = FabaHeights26, model = "logistic")
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 4315
#> Log-likelihood: -16742 (df = 4), AIC: 33493, BIC: 33518
#> 
#> Coefficients:
#>                Estimate Std. Error t value Pr(>|t|)    
#> b1:(Intercept)  69.1973     0.2997  230.90   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  58.4686     0.2051  285.13   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)   8.3831     0.1824   45.97   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual standard deviation: 11.72 on 4312 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 2.7e-06
```

[`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
fits several growth models to the same data, in parallel, and ranks them
by an information criterion, with the goodness of fit of
[`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md).
`fform`, `fix`, `link` and `start` can differ between the models, given
as lists named by the labels of the models; a model can be fitted more
than once under other labels, e.g. the logistic curve with an estimated
asymmetry (the Richards curve).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
curves of all the models over the data.

``` r

fits <- fitmodels(Height ~ DAS, data = FabaHeights26,
                  models = c("logistic", richards = "logistic", "gompertz", "hill", "weibull", "beta", "beta_capped",
                             "normal", "gamma", "chapmanrichards", "korf", "preecebaines", "linear"),
                  fix = list(richards = c(b5 = FALSE)), link = list(richards = c(b5 = "log")),
                  # the forestry curves from zero at sowing, instead of their default breast height of 1.3
                  start = list(chapmanrichards = c(b4 = 0), korf = c(b4 = 0)))
fits
#> Comparison of 13 growth models (Height ~ DAS), ranked by AIC:
#> 
#>  model           df   logLik     AIC deltaAIC     BIC  CCC.m  CCC.c RMSE.m
#>  weibull          4 -16739.5 33486.9     0.00 33512.4 0.9096 0.9096  1.267
#>  richards         5 -16739.2 33488.4     1.49 33520.3 0.9092 0.9092   1.26
#>  logistic         4 -16742.4 33492.8     5.87 33518.3 0.9096 0.9096  1.338
#>  normal           4 -16742.9 33493.8     6.90 33519.3 0.9099 0.9099  1.351
#>  beta_capped      4 -16754.9 33517.8    30.89 33543.3 0.9081 0.9081  1.609
#>  gamma            4 -16763.7 33535.4    48.53 33560.9 0.9101 0.9101  1.776
#>  hill             4 -16771.5 33551.0    64.09 33576.5 0.9097 0.9097  1.912
#>  gompertz         4 -16797.6 33603.2   116.32 33628.7 0.9092 0.9092  2.313
#>  chapmanrichards  4 -16799.2 33606.4   119.50 33631.9 0.9092 0.9092  2.336
#>  korf             4 -16850.3 33708.6   221.73 33734.1 0.9079 0.9079  2.972
#>  beta             4 -17134.0 34276.0   789.04 34301.4 0.8832 0.8832  5.396
#>  preecebaines     6 -16739.5 33491.1          33529.3 0.9092 0.9092  1.269
#>  linear           3 -17873.6 35753.1          35772.3 0.8361 0.8361   9.82
#>  RMSE.c       ME.m       ME.c converged
#>   11.71    0.08866    0.08866       yes
#>   11.71   0.004894   0.004894       yes
#>   11.72     0.1073     0.1073       yes
#>   11.72     0.1668     0.1668       yes
#>   11.75   -0.06091   -0.06091       yes
#>   11.78      0.381      0.381       yes
#>    11.8     0.3854     0.3854       yes
#>   11.87     0.5056     0.5056       yes
#>   11.87     0.5227     0.5227       yes
#>   12.01     0.7346     0.7346       yes
#>   12.83    -0.8241    -0.8241       yes
#>   11.71 -1.435e-07 -1.435e-07        no
#>   15.23  3.905e-07  3.905e-07        no
#> 
#> Models:
#>   logistic         logistic
#>   richards         logistic; fix c(b5 = FALSE); link c(b5 = "log")
#>   gompertz         gompertz
#>   hill             hill
#>   weibull          weibull
#>   beta             beta
#>   beta_capped      beta_capped
#>   normal           normal
#>   gamma            gamma
#>   chapmanrichards  chapmanrichards; start c(b4 = 0)
#>   korf             korf; start c(b4 = 0)
#>   preecebaines     preecebaines
#>   linear           linear
#> 
#> Selected by each criterion (converged fits): AIC weibull; AICsc weibull; BIC weibull; BICsc weibull; BICc weibull; CCC.m gamma; CCC.c gamma; RMSE.m richards; RMSE.c richards.
#> 
#> Not converged or failed, not ranked (summary() of a fit explains its warnings, with a fix):
#>   preecebaines: the largest absolute gradient is 0.009
#>   linear: the largest absolute gradient is 0.0011
#> deltaAIC: the difference to the best model. CCC: concordance correlation, RMSE: root mean squared error, ME: mean error; .m marginal (the mean observation of each time against the population curves), .c conditional (the observations against the fitted curves, with the random effects), see ?criteria.
plot(fits, models = c("logistic", "richards", "gompertz", "beta_capped", "linear"))
```

![](gcTMB_files/figure-html/unnamed-chunk-4-1.png)

[`predict()`](https://rdrr.io/r/stats/predict.html) gives confidence
intervals of the mean by the delta method and prediction intervals of
new observations; [`confint()`](https://rdrr.io/r/stats/confint.html)
gives Wald (default), profile likelihood (`method = "profile"`) or
parametric bootstrap intervals of the parameters, and
[`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
a bootstrap sample to reuse.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
validation plots of the residuals and the fitted curves; it labels the
observation with the largest residual, or with `outliers = TRUE` those
that a Bonferroni outlier test flags.

``` r

nd <- data.frame(DAS = seq(0, 125, by = 0.5))
ggplot(FabaHeights26, aes(x = DAS, y = Height)) +
  geom_point(colour = "grey60", size = 0.6, position = position_jitter(width = 0.5, height = 0)) +
  geom_line(data = cbind(nd, Height = predict(fit, newdata = nd)), colour = "black") +
  labs(x = "Days after sowing", y = "Height (cm)") +
  theme_gcTMB()
```

![](gcTMB_files/figure-html/unnamed-chunk-5-1.png)

``` r

confint(fit)
#>                    2.5 %    97.5 %
#> b1:(Intercept) 68.609783 69.784886
#> b2:(Intercept) 58.066586 58.870628
#> b3:(Intercept)  8.025585  8.740651
#> sigma          11.473127 11.967608
```

## Other explanatory variables

The x-axis need not be time: in a height-diameter model of
`PineHeightDiameter`, the height grows with the diameter, from the
breast height of 1.3 m, the intercept $`b_4`$ of the Chapman-Richards
curve:

``` r

fithd <- gcTMB(Height ~ DBH, rform = b1 ~ 1 | Plot, data = PineHeightDiameter,
               model = "chapmanrichards", start = c(b4 = 1.3))
nd <- data.frame(DBH = seq(0, 52, by = 0.5))
ggplot(PineHeightDiameter, aes(x = DBH, y = Height)) +
  geom_point(colour = "grey60", size = 0.8) +
  geom_line(data = cbind(nd, Height = predict(fithd, newdata = nd, random = FALSE)), colour = gcTMBpalette(1)) +
  labs(x = "Diameter at breast height (cm)", y = "Height (m)",
       title = "Scots pines: Chapman-Richards curve from breast height") +
  theme_gcTMB()
```

![](gcTMB_files/figure-html/unnamed-chunk-6-1.png)

## Fixed and random effects

Covariates on the parameters are formulas in `fform`, and random effects
in `rform`. Here the soil type and the genotype, and their interaction,
act on the asymptote $`b_1`$ and the time of the maximum growth rate
$`b_2`$, and each plant has correlated random effects on both:

``` r

fitre <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Soil * Genotype, rform = b1 + b2 ~ 1 | Plant_ID,
               data = FabaHeights26)
fitre
#> Call:
#> gcTMB(form = Height ~ DAS, fform = b1 + b2 ~ Soil * Genotype, 
#>     rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Coefficients:
#>               b1:(Intercept)                  b1:SoilSandy  
#>                      73.0877                      -15.3593  
#>           b1:GenotypeMelodie            b1:GenotypeNavarra  
#>                       7.6543                        9.3910  
#>            b1:GenotypeStella  b1:SoilSandy:GenotypeMelodie  
#>                       4.7615                       -5.1604  
#> b1:SoilSandy:GenotypeNavarra   b1:SoilSandy:GenotypeStella  
#>                      -2.0035                       -2.8333  
#>               b2:(Intercept)                  b2:SoilSandy  
#>                      60.6671                       -3.0798  
#>           b2:GenotypeMelodie            b2:GenotypeNavarra  
#>                      -2.1506                        0.3390  
#>            b2:GenotypeStella  b2:SoilSandy:GenotypeMelodie  
#>                      -3.0492                       -0.6607  
#> b2:SoilSandy:GenotypeNavarra   b2:SoilSandy:GenotypeStella  
#>                       0.4351                        0.7143  
#>               b3:(Intercept)  
#>                       7.9614  
#> 
#> Random effects:
#>  Groups   Name Std.Dev. Corr
#>  Plant_ID b1   12.37        
#>           b2   2.97     0.75
#> 
#> Residual standard deviation: 3.711
trts <- expand.grid(Soil = c("Loamy", "Sandy"), Genotype = c("Lynx", "Melodie", "Navarra", "Stella"))
```

[`anova()`](https://rdrr.io/r/stats/anova.html) gives likelihood ratio
tests of nested models, for the fixed effects and for the random
effects; `test = "boot"` a parametric bootstrap test, and `test = "F"`
F-tests for models without random effects.

``` r

fitre0 <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Soil + Genotype, rform = b1 + b2 ~ 1 | Plant_ID,
                data = FabaHeights26)
anova(fitre0, fitre)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar   AIC   BIC logLik deviance     LR Df Pr(>LR)
#> fitre0   15 25463 25559 -12716    25433                  
#> fitre    21 25470 25604 -12714    25428 5.3115  6  0.5045
```

[`drop1()`](https://rdrr.io/r/stats/add1.html) is the first step in
simplifying such a factorial model: it fits the model again without each
term that can be removed under marginality, for each parameter
separately, and compares each refit with the full model by a likelihood
ratio test, AIC, BIC and BICc. Here only the interaction can go, from
$`b_1`$ or from $`b_2`$. The refits start from the estimates of the fit
and keep its other arguments, here `restart = TRUE` so that all the fits
pass
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
(column `converged`); they run in parallel after
`future::plan(future::multisession)`.

``` r

fitrer <- refit(fitre, control = gcTMBcontrol(restart = TRUE), startfrom = "fit")
drop1(fitrer)
#> Single term deletions of the fixed effects of gcTMB model
#> fform: b1 + b2 ~ Soil * Genotype
#> 
#>                   Df logLik   AIC   BIC  BICc     LR Pr(>LR) converged
#> <none>               -12714 25470 25604 25554                      yes
#> b1: Soil:Genotype  3 -12715 25466 25580 25539 1.7583    0.62       yes
#> b2: Soil:Genotype  3 -12715 25466 25581 25539 2.1152    0.55       yes
#> 
#> The smaller models, fform of each refit:
#>   b1: Soil:Genotype  list(b1 ~ Soil + Genotype, b2 ~ Soil*Genotype)
#>   b2: Soil:Genotype  list(b1 ~ Soil*Genotype, b2 ~ Soil + Genotype)
#> 
#> Lowest BIC: without b1: Soil:Genotype (BIC 25580.2, full model
#> 25603.5). The suggested simpler model is the one without it:
#>   fform = list(b1 ~ Soil + Genotype, b2 ~ Soil*Genotype)
#> fitted in attr(, "fits")[["b1: Soil:Genotype"]]; call drop1() on it for the next step.
```

[`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
repeats such steps until nothing more can be dropped (backward
elimination, `method = "drop"`): each round drops the term with the
largest p-value above `p.drop` (0.05 by default) or, with
`criterion = "AIC"`, `"BIC"` or `"BICc"`, the term whose removal lowers
the criterion the most, and the terms of `mechanistic` are never
dropped. It returns the final model (`$fit`) and the path, the term
dropped in each round with its test and the criteria (see the vignette
*Fixed and random effects*); the tests of the final model are
optimistic, as its terms were selected on the same data.

``` r

cm <- createmodel(fitrer, criterion = "BICc", mechanistic = b1 ~ Genotype)
cm
```

For covariates outside the design, `method = "scm+"` searches candidate
relations instead, adding the most significant one in each step (p \<
0.01) and removing those that no longer hold up at the end (p \> 0.001),
with the terms of `fform` as the base model:

``` r

fitg <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 + b2 ~ 1 | Plant_ID,
              data = FabaHeights26)
createmodel(fitg, method = "scm+", covariates = b1 + b2 ~ Soil * Treatment)
```

`method = "cossac"` and `"samba"` work from the random effects drawn
from their conditional distribution, and need far fewer refits; SAMBA
also selects the correlations of the random effects, the variance
function and the correlation of the residuals. `verbose = TRUE` reports
each step and the model they identified:

``` r

set.seed(1)
createmodel(fitg, method = "cossac", covariates = b1 + b2 ~ Soil * Treatment, verbose = TRUE)
```

The vignette *Building a model: SCM and SAMBA*
([`vignette("model-building")`](https://emilskindersoe.github.io/gcTMB/articles/model-building.md))
runs SCM and SCM+ on a model with fixed effects and SAMBA on a mixed
model.

`plot(type = "curves")` draws the curves of the plants and, next to
them, the population curves of each soil type and genotype and their
growth rates, with their 95% confidence intervals:

``` r

p <- plot(fitre, type = "curves", xgrid = seq(0, 125, by = 0.5), draw = FALSE)
p$curves_plot + labs(x = "Days after sowing", colour = "Genotype", linetype = "Soil",
                title = "Curve of each plant (thin) and of each soil and genotype (thick)")
```

![](gcTMB_files/figure-html/unnamed-chunk-13-1.png)

[`setvcov()`](https://emilskindersoe.github.io/gcTMB/reference/setvcov.md)
gives the fit with the sandwich (cluster-robust) covariance of the
estimates, clustered by default by the plants, which all Wald standard
errors, tests and intervals then use; it is approximately valid also
with a misspecified variance or correlation within the plants (see the
vignette *Fixed and random effects*):

``` r

summary(setvcov(fitre))$coefficients[1:4, ]
#>                      Estimate Std. Error   z value     Pr(>|z|)
#> b1:(Intercept)      73.087680   1.419576 51.485576 0.000000e+00
#> b1:SoilSandy       -15.359347   3.069174 -5.004391 5.603902e-07
#> b1:GenotypeMelodie   7.654341   2.391118  3.201155 1.368778e-03
#> b1:GenotypeNavarra   9.390990   2.148408  4.371139 1.236000e-05
```

[`fixef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
[`ranef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
and
[`VarCorr()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
extract the fixed effects, the predicted random effects and their
covariance matrices. Random effects can have several terms, nested or
crossed grouping factors, and random slopes; see the vignette *Fixed and
random effects*. With nested grouping factors, e.g. the plants within
their plots, `random` of
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) chooses the
level of the curves: `FALSE` for the population curve, the outer factor
for the curve of the plot, and both factors (or `TRUE`) for the curve of
the plant:

``` r

fitn <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 ~ 1 | Plot_ID/Plant_ID,
              data = FabaHeights26)
nd <- data.frame(Genotype = "Melodie", Plot_ID = 1, Plant_ID = "1_1", DAS = 80)
c(population = predict(fitn, newdata = nd, random = FALSE),
  plot = predict(fitn, newdata = nd, random = "Plot_ID"),
  plant = predict(fitn, newdata = nd, random = c("Plot_ID", "Plant_ID")))
#> population       plot      plant 
#>   66.42528   71.13222   72.01444
```

## Count data and other distributions

The `family` argument gives the distribution of the response:
“gaussian”, “lognormal”, “poisson”, “nbinom2”, “nbinom1”, “binomial”,
“betabinomial” or “beta”. The pods of `FabaCounts23` are zero at the
first counts, so the threshold $`b_4`$, the time of the first pods, is
estimated.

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

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) checks a count
model with randomised quantile residuals; the vignette *Fixed and random
effects* explains them and simulation-based residuals.

## Timing and maximum growth rates

[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
gives the times at which the curves reach a percentage of their
asymptote (or a given response, `type = "absolute"`), and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
the maximum growth rate, its timing and the fraction of the asymptote
reached then, with standard errors by automatic differentiation and the
delta method, and confidence intervals by
[`confint()`](https://rdrr.io/r/stats/confint.html):

``` r

timeto(fitre, level = 90, newdata = trts, random = FALSE)
#> Times to reach the percentages of the asymptote:
#> 
#>  Soil  Genotype  90%    SE
#>  Loamy Lynx     78.2 0.515
#>  Sandy Lynx     75.1 0.534
#>  Loamy Melodie  76.0 0.511
#>  Sandy Melodie  72.3 0.527
#>  Loamy Navarra  78.5 0.510
#>  Sandy Navarra  75.9 0.523
#>  Loamy Stella   75.1 0.511
#>  Sandy Stella   72.8 0.526
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
maxrate(fitre, newdata = trts)
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and fraction of the asymptote reached at tmax (fraction):
#> 
#>  Soil  Genotype tmax    SE rate     SE fraction       SE
#>  Loamy Lynx     60.7 0.499 2.30 0.0635    0.500 1.97e-05
#>  Sandy Lynx     57.6 0.520 1.81 0.0628    0.500 2.94e-05
#>  Loamy Melodie  58.5 0.495 2.54 0.0638    0.500 2.53e-05
#>  Sandy Melodie  54.8 0.513 1.89 0.0629    0.499 4.07e-05
#>  Loamy Navarra  61.0 0.493 2.59 0.0640    0.500 1.87e-05
#>  Sandy Navarra  58.4 0.508 2.05 0.0631    0.500 2.63e-05
#>  Loamy Stella   57.6 0.495 2.45 0.0637    0.500 2.82e-05
#>  Sandy Stella   55.3 0.512 1.88 0.0629    0.500 3.85e-05
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
```

Without `newdata`, the curves are those of all the combinations of the
levels of the covariates.
[`summary()`](https://rdrr.io/r/base/summary.html) gives their estimates
as intercepts and contrasts, and
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the levels of each covariate averaged over the others, its main
effects. The times and rates have interactions even when the model has
none, as they depend on the parameters nonlinearly; they are estimated,
but shown and tested only with `pinteractions = TRUE` (see
[`?maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)):

``` r

partest(maxrate(fitre), parm = "rate")
#> Differences to the reference of the maximum growth rate (rate):
#> 
#> quantity = rate, Soil, averaged over Genotype:
#> Reference: Soil=Loamy (estimate 2.468, 95% CI 2.4 to 2.535)
#>  contrast                estimate     SE z.ratio lower.CL upper.CL p.value
#>  Soil=Sandy - Soil=Loamy   -0.561 0.0439   -12.8   -0.647   -0.474  <.0001
#> 
#> quantity = rate, Genotype, averaged over Soil:
#> Reference: Genotype=Lynx (estimate 2.055, 95% CI 1.966 to 2.144)
#>  contrast                         estimate     SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx    0.160 0.0618    2.59   0.0140    0.306
#>  Genotype=Navarra - Genotype=Lynx    0.263 0.0619    4.26   0.1175    0.409
#>  Genotype=Stella - Genotype=Lynx     0.106 0.0618    1.71  -0.0403    0.252
#>  p.value
#>   0.0270
#>   <.0001
#>   0.2106
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 1 or 3 comparisons per family.
#> P value adjustment: single-step (Dunnett) method for 1 or 3 tests per family.
```

With `interaction = TRUE`,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the contrasts between the groups of `by`: here whether each
genotype’s asymptote differs from the mean of the others by a different
amount on the two soils, every genotype a reference
(`ref = as.list(1:4)`) in one family (see the vignette *Fixed and random
effects*):

``` r

partest(fitre, parm = "b1", contrasts = "rest", ref = as.list(1:4), by = "Soil", interaction = TRUE)
#> Interaction contrasts: the reference minus the mean of the other curves, compared between the groups of Soil of b1 (asymptote):
#> 
#>  contrast                                              estimate   SE z.ratio
#>  (Genotype=Lynx - rest) x (Soil=Sandy - Soil=Loamy)       3.332 3.22   1.036
#>  (Genotype=Melodie - rest) x (Soil=Sandy - Soil=Loamy)   -3.548 3.22  -1.103
#>  (Genotype=Navarra - rest) x (Soil=Sandy - Soil=Loamy)    0.661 3.22   0.205
#>  (Genotype=Stella - rest) x (Soil=Sandy - Soil=Loamy)    -0.445 3.22  -0.138
#>  lower.CL upper.CL p.value
#>     -4.61    11.27  0.6896
#>    -11.49     4.39  0.6443
#>     -7.28     8.60  0.9962
#>     -8.38     7.49  0.9988
#> 
#> rest: the mean of the other curves, with equal weights.
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step method for 4 comparisons.
#> P value adjustment: single-step method for 4 tests.
```

`subset` selects the curves compared by a logical expression in their
covariates, as [`subset()`](https://rdrr.io/r/base/subset.html) of base
R, e.g. two genotypes on loamy soil:

``` r

partest(fitre, parm = "b1", subset = Soil == "Loamy" & Genotype %in% c("Lynx", "Melodie"))
#> Differences to the reference of b1 (asymptote):
#> 
#> Reference: Soil=Loamy, Genotype=Lynx (estimate 73.09, 95% CI 69.22 to 76.95)
#>  Soil,Genotype estimate   SE z.ratio lower.CL upper.CL p.value
#>  Loamy,Melodie     7.65 2.79    2.75     2.15     13.2  0.0060
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 1 comparisons.
#> P value adjustment: single-step (Dunnett) method for 1 tests.
```

[`predict()`](https://rdrr.io/r/stats/predict.html) with `deriv = 1`
gives the growth rate of the curves at any time, the derivative of the
curve by automatic differentiation, with confidence intervals by the
delta method, e.g. of Lynx on loamy soil at day 50:

``` r

predict(fitre, newdata = data.frame(trts[1, ], DAS = 50), random = FALSE, deriv = 1, interval = "confidence")
#>        fit   se.fit      lwr      upr
#> 1 1.510557 0.038561 1.434979 1.586135
```

Whether a significant effect also matters in practice can be judged with
[`viewfit()`](https://emilskindersoe.github.io/gcTMB/reference/viewfit.md),
an app that sets each parameter to the values the model estimates for
it, or anywhere in between by a slider, and compares the curves and
growth rates that result (see
[`?viewfit`](https://emilskindersoe.github.io/gcTMB/reference/viewfit.md)):

``` r

viewfit(fitre)
```

[`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) gives
the area under the curves between two times (by default the range of the
data), with standard errors by the delta method;
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the areas of the curves, as it compares times and rates:

``` r

a <- auc(fitre, newdata = trts)
a
#> Areas under the curves between the times [from,to]:
#> 
#>  Soil  Genotype [28,122]    SE
#>  Loamy Lynx         4472  98.1
#>  Sandy Lynx         3706 108.1
#>  Loamy Melodie      5111 100.1
#>  Sandy Melodie      4030 112.8
#>  Loamy Navarra      5019  95.0
#>  Sandy Navarra      4131 104.5
#>  Loamy Stella       4996 102.6
#>  Sandy Stella       3965 112.0
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
partest(a, ratio = TRUE)
#> Differences to the reference of the areas under the curves between the times [from,to]:
#> 
#> interval = [28,122]:
#> Reference: Soil=Loamy, Genotype=Lynx (estimate 4472, 95% CI 4280 to 4664)
#>  Soil,Genotype estimate     SE z.ratio ratio lower.CL upper.CL p.value
#>  Sandy,Lynx     -0.1879 0.0365   -5.15 0.829    0.753    0.912  <.0001
#>  Loamy,Melodie   0.1334 0.0294    4.54 1.143    1.058    1.235  <.0001
#>  Sandy,Melodie  -0.1040 0.0356   -2.93 0.901    0.821    0.989  0.0213
#>  Loamy,Navarra   0.1154 0.0290    3.99 1.122    1.040    1.211  0.0005
#>  Sandy,Navarra  -0.0793 0.0335   -2.37 0.924    0.846    1.009  0.0975
#>  Loamy,Stella    0.1107 0.0300    3.69 1.117    1.032    1.209  0.0016
#>  Sandy,Stella   -0.1203 0.0358   -3.36 0.887    0.807    0.974  0.0052
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 7 comparisons per interval.
#> P value adjustment: single-step (Dunnett) method for 7 tests per interval.
```

With `b1type = "rate"`, $`b_1`$ is the maximum growth rate, so that
covariates on $`b_1`$ are effects on the maximum growth rate:
[`anova()`](https://rdrr.io/r/stats/anova.html) tests whether they
differ, and
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
with `contrasts = "tukey"` compares all pairs of genotypes, by Tukey’s
method with simultaneous confidence intervals.

``` r

fitpr <- gcTMB(Pods ~ DAS, fform = b1 + b2 ~ Genotype, rform = b1 ~ 1 | Tube_ID, data = FabaCounts23,
               family = "poisson", fix = c(b4 = FALSE), b1type = "rate", link = c(b1 = "log"))
partest(fitpr, newdata = genotypes, contrasts = "tukey")
#> Pairwise differences of b1 (maximum growth rate) on the scale of its log link:
#> 
#>  contrast                           estimate    SE z.ratio ratio lower.CL
#>  Genotype=Capri - Genotype=Aurora    -0.3002 0.232  -1.296 0.741    0.383
#>  Genotype=ILB938 - Genotype=Aurora   -0.4572 0.231  -1.976 0.633    0.327
#>  Genotype=Lynx - Genotype=Aurora      0.2752 0.231   1.192 1.317    0.682
#>  Genotype=Melodie - Genotype=Aurora   0.5368 0.245   2.191 1.711    0.851
#>  Genotype=Navara - Genotype=Aurora    0.1767 0.232   0.762 1.193    0.616
#>  Genotype=ILB938 - Genotype=Capri    -0.1570 0.218  -0.722 0.855    0.460
#>  Genotype=Lynx - Genotype=Capri       0.5754 0.217   2.649 1.778    0.958
#>  Genotype=Melodie - Genotype=Capri    0.8370 0.232   3.610 2.309    1.193
#>  Genotype=Navara - Genotype=Capri     0.4769 0.218   2.186 1.611    0.865
#>  Genotype=Lynx - Genotype=ILB938      0.7324 0.217   3.376 2.080    1.121
#>  Genotype=Melodie - Genotype=ILB938   0.9940 0.232   4.288 2.702    1.396
#>  Genotype=Navara - Genotype=ILB938    0.6339 0.218   2.907 1.885    1.013
#>  Genotype=Melodie - Genotype=Lynx     0.2616 0.231   1.130 1.299    0.672
#>  Genotype=Navara - Genotype=Lynx     -0.0985 0.218  -0.453 0.906    0.488
#>  Genotype=Navara - Genotype=Melodie  -0.3601 0.232  -1.549 0.698    0.360
#>  upper.CL p.value
#>      1.43  0.7876
#>      1.22  0.3559
#>      2.54  0.8418
#>      3.44  0.2403
#>      2.31  0.9746
#>      1.59  0.9801
#>      3.30  0.0846
#>      4.47  0.0043
#>      3.00  0.2429
#>      3.86  0.0091
#>      5.23  0.0003
#>      3.51  0.0417
#>      2.51  0.8704
#>      1.68  0.9975
#>      1.35  0.6328
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Tukey) method for 15 comparisons.
#> P value adjustment: single-step (Tukey) method for 15 tests.
```

With `cld = TRUE`,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
adds a compact letter display: the estimates of the curves with letters,
such that genotypes sharing a letter do not differ significantly at the
0.05 level by the same Tukey tests, with “a” for the largest maximum
growth rate. Letters invite reading “not significantly different” as
“equal”, so they are best read with the comparisons below them (see
[`?partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)):

``` r

partest(fitpr, newdata = genotypes, cld = TRUE)
#> Estimates of b1 (maximum growth rate), with a compact letter display:
#> 
#>  curve             mean    SE lower.CL upper.CL exp(mean) exp.lower exp.upper
#>  Genotype=Aurora  1.004 0.191    0.630    1.378      2.73      1.88      3.97
#>  Genotype=Capri   0.704 0.174    0.364    1.044      2.02      1.44      2.84
#>  Genotype=ILB938  0.547 0.172    0.210    0.885      1.73      1.23      2.42
#>  Genotype=Lynx    1.279 0.172    0.943    1.616      3.59      2.57      5.03
#>  Genotype=Melodie 1.541 0.189    1.170    1.912      4.67      3.22      6.76
#>  Genotype=Navara  1.181 0.173    0.841    1.521      3.26      2.32      4.58
#>  group
#>    a c
#>     bc
#>      c
#>    ab 
#>    a  
#>    ab 
#> 
#> Confidence limits of the means: unadjusted, 0.95.
#> Means on the log scale, with exp(mean) and its limits on the original scale.
#> Curves sharing a letter do not differ significantly at the 0.05 level (single-step (Tukey) method for 15 comparisons).
#> 
#> Pairwise differences of b1 (maximum growth rate) on the scale of its log link:
#> 
#>  contrast                           estimate    SE z.ratio ratio lower.CL
#>  Genotype=Capri - Genotype=Aurora    -0.3002 0.232  -1.296 0.741    0.383
#>  Genotype=ILB938 - Genotype=Aurora   -0.4572 0.231  -1.976 0.633    0.327
#>  Genotype=Lynx - Genotype=Aurora      0.2752 0.231   1.192 1.317    0.682
#>  Genotype=Melodie - Genotype=Aurora   0.5368 0.245   2.191 1.711    0.851
#>  Genotype=Navara - Genotype=Aurora    0.1767 0.232   0.762 1.193    0.616
#>  Genotype=ILB938 - Genotype=Capri    -0.1570 0.218  -0.722 0.855    0.460
#>  Genotype=Lynx - Genotype=Capri       0.5754 0.217   2.649 1.778    0.958
#>  Genotype=Melodie - Genotype=Capri    0.8370 0.232   3.610 2.309    1.193
#>  Genotype=Navara - Genotype=Capri     0.4769 0.218   2.186 1.611    0.865
#>  Genotype=Lynx - Genotype=ILB938      0.7324 0.217   3.376 2.080    1.121
#>  Genotype=Melodie - Genotype=ILB938   0.9940 0.232   4.288 2.702    1.396
#>  Genotype=Navara - Genotype=ILB938    0.6339 0.218   2.907 1.885    1.013
#>  Genotype=Melodie - Genotype=Lynx     0.2616 0.231   1.130 1.299    0.672
#>  Genotype=Navara - Genotype=Lynx     -0.0985 0.218  -0.453 0.906    0.488
#>  Genotype=Navara - Genotype=Melodie  -0.3601 0.232  -1.549 0.698    0.360
#>  upper.CL p.value
#>      1.43  0.7876
#>      1.22  0.3559
#>      2.54  0.8418
#>      3.44  0.2403
#>      2.31  0.9746
#>      1.59  0.9801
#>      3.30  0.0846
#>      4.47  0.0043
#>      3.00  0.2429
#>      3.86  0.0091
#>      5.23  0.0003
#>      3.51  0.0417
#>      2.51  0.8704
#>      1.68  0.9975
#>      1.35  0.6328
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Tukey) method for 15 comparisons.
#> P value adjustment: single-step (Tukey) method for 15 tests.
```

## Correlation structures

The residuals of the gaussian and lognormal families can be correlated
within individuals. Over time,
[`corAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
for integer times and
[`corCAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
for continuous times have the correlation $`\rho^{|t - s|}`$ of
residuals at times $`s`$ and $`t`$.
[`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
fits a model again with a component changed and its other arguments
reused, here `fitre` with a correlation structure
([`update()`](https://rdrr.io/r/stats/update.html), in contrast, sets
parameters without fitting again, see the vignette *Simulation*):

``` r

fitrec <- refit(fitre, correlation = corCAR1(value = 0.9, form = ~ DAS | Plant_ID))
corpars(fitrec)
#>       rho 
#> 0.8507641
anova(fitre, fitrec)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar   AIC   BIC logLik deviance     LR Df   Pr(>LR)    
#> fitre    21 25470 25604 -12714    25428                        
#> fitrec   22 25252 25392 -12604    25208 219.34  1 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

`plot(type = "correlation")` draws the semivariogram of the residuals,
half the mean squared difference of two residuals of a plant by the time
between them, with that of the fitted structure; the vignette
*Correlation structures* explains how to read it:

``` r

plot(fitrec, type = "correlation")
```

![](gcTMB_files/figure-html/unnamed-chunk-27-1.png)

In space,
[`corExp()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
and
[`corGaus()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
have the correlation $`(1 - n) \exp(-d/r)`$ and
$`(1 - n) \exp(-(d/r)^2)`$ of residuals a distance $`d`$ apart, with a
range $`r`$ and, with `nugget = TRUE`, a nugget $`n`$: the share of the
residual variance that is independent between observations, such as
measurement error. With the positions of trees in their plots,
e.g. `corExp(form = ~ X + Y | Plot, nugget = TRUE)`, the residuals of
neighbouring trees are correlated. `residuals(type = "normalized")`
gives residuals that are independent under the model. The vignette
*Correlation structures* describes the models and their likelihood, with
an example of spatial correlation.

## Variance functions

The residual variance of the gaussian and lognormal families can change
over the course of growth, with a variance function in the argument
`variance`:
[`varIdent()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
gives each stratum its own variance,
[`varPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
and
[`varConstPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
a power,
[`varExp()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
an exponential and
[`varPoly()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
a polynomial of a covariate, the fitted curve `fitted(.)` (the default),
its growth rate `rate(.)`, largest at the inflection point, or a
variable of the data;
[`varComb()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
multiplies several of them, e.g. `varComb(varPower(), varExp())` for a
standard deviation largest in the middle of growth. Here the residual
standard deviation is a constant plus a power of the fitted curve,
$`\sigma (c + |\hat y|^{\delta})`$, besides the random effects of the
plants; `restart = TRUE` optimises once more from the estimates, as the
first optimisation stops just short of convergence:

``` r

fitrev <- refit(fitre, variance = varConstPower(), control = gcTMBcontrol(restart = TRUE))
varpars(fitrev)
#>     const     power 
#> 19.576472  1.094568
anova(fitre, fitrev)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar   AIC   BIC logLik deviance     LR Df   Pr(>LR)    
#> fitre    21 25470 25604 -12714    25428                        
#> fitrev   23 23577 23724 -11766    23531 1896.3  2 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

`plot(type = "variance")` draws the residual standard deviation of the
population curves at the x values of `xgrid`, with the standard
deviation of the residuals of each day as points:

``` r

plot(fitrev, type = "variance", xgrid = seq(0, 125, by = 0.5))
```

![](gcTMB_files/figure-html/unnamed-chunk-29-1.png)

[`predict()`](https://rdrr.io/r/stats/predict.html) gives confidence
intervals of the population curves by the delta method, here of the soil
types and genotypes:

``` r

nd <- merge(trts, data.frame(DAS = seq(0, 125, by = 0.5)))
ci <- cbind(nd, predict(fitrev, newdata = nd, random = FALSE, interval = "confidence"))
ci$trt <- paste(ci$Soil, ci$Genotype, sep = ", ")
ggplot(ci, aes(x = DAS, y = fit, colour = trt, fill = trt)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line() +
  scale_colour_gcTMB() +
  scale_fill_gcTMB() +
  labs(x = "Days after sowing", y = "Height (cm)", colour = "Soil, genotype", fill = "Soil, genotype") +
  theme_gcTMB()
```

![](gcTMB_files/figure-html/unnamed-chunk-30-1.png)

The vignette *Variance functions* shows how variance functions change
the confidence intervals of a curve, and how they trade off against
random effects and autocorrelation.

## Simulation

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws new
responses from a fitted model, at the observed times or for new times
and individuals in `newdata`, with new random effects (`re = "new"`;
`re = "fitted"` keeps those of the fitted individuals) and
autocorrelated residuals;
[`update()`](https://rdrr.io/r/stats/update.html) sets the parameters of
a true model. Refitting the model to simulated data recovers its
parameters, e.g. the autocorrelation:

``` r

design <- expand.grid(DAS = seq(28, 122, by = 7), Plant_ID = paste0("p", 1:30), Soil = "Loamy",
                      Genotype = "Lynx")
design$Height <- simulate(fitrec, nsim = 1, seed = 1, newdata = design)[[1]]
fitsim <- gcTMB(Height ~ DAS, rform = b1 + b2 ~ 1 | Plant_ID, data = design,
                correlation = corCAR1(value = 0.9, form = ~ DAS | Plant_ID))
c(true = corpars(fitrec), estimate = corpars(fitsim))
#>     true.rho estimate.rho 
#>    0.8507641    0.8181344
```

The vignette *Simulation* repeats this for many data sets.

## Convergence

[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
checks that the log-likelihood is finite, that the optimiser reports
convergence with a largest absolute gradient below $`10^{-3}`$, and that
the Hessian is positive definite. With few groups and several correlated
random effects, the likelihood is often so flat in some directions that
`nlminb` reports “singular convergence” or “false convergence”, or stops
with a gradient slightly above $`10^{-3}`$, although it is at the
maximum. With `control = list(restart = TRUE)`, such a fit is optimised
once more from its estimates; the fit keeps the better optimum, and
`fit$restart$improvement` holds the improvement of the log-likelihood.
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
accepts a fit that the restart improved by less than `lltol`
($`10^{-6}`$ by default), since its maximum is stable. In a simulation
study that does not need standard errors, `sdreport = FALSE` saves about
a quarter of the time of each fit, but then the Hessian is not checked.
For a long fit, `verbose = TRUE` in
[`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
prints each stage of the fit with its time, and the negative
log-likelihood and largest absolute gradient every 10 iterations of the
optimiser (`verbose = 5` every 5). The other vignettes use
`restart = TRUE` for the fits with several random effects.

Further diagnostics, as `diagnose()` of glmmTMB, are notes of
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
(attribute `notes`, only when it finds something) that do not decide the
convergence: coefficients that are large on a log or logit scale, an
asymptote far beyond the data, and covariates on very different scales.
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`anova()`](https://rdrr.io/r/stats/anova.html) note when their
asymptotic tests rest on few data, random effects with fewer than 10
groups, and point to the parametric bootstrap
(`confint(method = "boot")`, `anova(test = "boot")`).
