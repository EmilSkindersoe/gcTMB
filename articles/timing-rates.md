# Timing and maximum growth rates

This vignette covers the times at which growth curves reach a level of
their asymptote,
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
the maximum growth rates and their timing,
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
and the area under the curves between two times,
[`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md), for
the heights of children of the Berkeley Child Guidance Study. The table
of the inflection points and maximum growth rates of the growth models
is in the vignette *Growth models and their parameters*.

## The Preece-Baines model

The heights of the children of `BerkeleyGrowth` (see
[`?BerkeleyGrowth`](https://emilskindersoe.github.io/gcTMB/reference/BerkeleyGrowth.md))
are not a single sigmoid curve: their growth slows down through
childhood, speeds up in the pubertal growth spurt, and stops at the
adult height. Model 1 of Preece and Baines (1978) describes this with
five parameters,

``` math
 h(t) = b_1 - \frac{2 (b_1 - b_3)}{\exp(b_4 (t - b_2)) + \exp(b_5 (t - b_2))}, 
```

the adult height $`b_1`$, the age $`b_2`$ in the middle of puberty, the
height $`b_3`$ at that age, and the rates $`b_4`$ and $`b_5`$ of growth
before and during puberty. The heights were measured from 1.75 years on;
the model is fitted from 2 years, first for the girls:

``` r

library(gcTMB)
library(ggplot2)
berkeley <- subset(BerkeleyGrowth, Age >= 2 & !is.na(Height))
girls <- subset(berkeley, Sex == "female")
fitg <- gcTMB(Height ~ Age, data = girls, model = "preecebaines")
summary(fitg)
#> Call:
#> gcTMB(form = Height ~ Age, data = girls, model = "preecebaines")
#> 
#> Model:  preecebaines
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 1911
#> Log-likelihood: -6089 (df = 6), AIC: 12190, BIC: 12223
#> 
#> Coefficients:
#>                 Estimate Std. Error t value Pr(>|t|)    
#> b1:(Intercept) 1.663e+02  3.242e-01  513.05   <2e-16 ***
#> --------------------------------------------------------
#> b2:(Intercept) 1.193e+01  1.068e-01  111.72   <2e-16 ***
#> --------------------------------------------------------
#> b3:(Intercept) 1.540e+02  4.734e-01  325.37   <2e-16 ***
#> --------------------------------------------------------
#> b4:(Intercept) 1.181e-01  3.554e-03   33.22   <2e-16 ***
#> --------------------------------------------------------
#> b5:(Intercept) 8.819e-01  5.776e-02   15.27   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual standard deviation: 5.863 on 1906 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 6.8e-07
ages <- data.frame(Age = seq(2, 21, by = 0.05))
ggplot(girls, aes(x = Age, y = Height)) +
  geom_line(aes(group = ID), colour = "grey70") +
  geom_line(data = cbind(ages, Height = predict(fitg, newdata = ages)), colour = gcTMBpalette(1), linewidth = 1) +
  labs(x = "Age (years)", y = "Height (cm)") +
  theme_gcTMB()
```

![](timing-rates_files/figure-html/unnamed-chunk-1-1.png)

## Time to reach a level of the asymptote

[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
gives the times at which a curve reaches a percentage of its asymptote,
here the ages at which the girls reach 90%, 95% and 99% of their adult
height, with standard errors by automatic differentiation. With
`type = "absolute"`, the times at which the curve reaches given
responses, here a height of 150 cm.

``` r

tt <- timeto(fitg, level = c(90, 95, 99))
tt
#> Times to reach the percentages of the asymptote:
#> 
#>   90%     SE  95%  SE  99%    SE
#>  11.3 0.0627 12.6 0.1 14.9 0.218
timeto(fitg, level = 150, type = "absolute")
#> Times to reach the responses:
#> 
#>  y=150     SE
#>   11.3 0.0439
```

[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald intervals
by default, `method = "profile"` profile likelihood intervals and
`method = "boot"` parametric bootstrap intervals.

``` r

confint(tt)
#>        2.5 %   97.5 %
#> 90% 11.14867 11.39441
#> 95% 12.45152 12.84439
#> 99% 14.44944 15.30572
confint(tt, method = "profile")
#>        2.5 %   97.5 %
#> 90% 11.15086 11.39731
#> 95% 12.46196 12.85775
#> 99% 14.47672 15.33976
```

## Maximum growth rate

[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
gives the time of the maximum growth rate (`tmax`), the maximum growth
rate there (`rate`), and the proportion of total growth at that time,
$`f(t_m)/b_1`$ (`fraction`). The standard errors are by the delta
method. [`confint()`](https://rdrr.io/r/stats/confint.html) works as for
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
except that `method = "profile"` gives Wald intervals for `fraction`.
The growth rate of the Preece-Baines curve is highest in early childhood
and falls until the take-off of the pubertal growth spurt;
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
gives the peak of the spurt, the peak height velocity, and the age at
which it is reached. It is close to, but not the same as, the middle of
puberty $`b_2`$.

``` r

mr <- maxrate(fitg)
mr
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and fraction of the asymptote reached at tmax (fraction):
#> 
#>  tmax  SE rate    SE fraction      SE
#>  10.9 0.2 6.83 0.184    0.883 0.00762
confint(mr, method = "profile")
#>               2.5 %     97.5 %
#> tmax     10.4171679 11.2174743
#> rate      6.4965849  7.2257125
#> fraction  0.8684475  0.8983488
```

## Area under the curve

[`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) gives
the area under the fitted curve between two times,
$`\int_{t_0}^{t_1} f(t)\,dt`$, in units of the response times units of
time: e.g. the area under the disease progress curve (AUDPC) in plant
pathology, the tumour burden over a period, or the cumulative biomass.
Divided by the length of the interval it is the mean response over the
interval. By default the interval is the range of the times in the data;
`from` and `to` give one or several intervals, here the whole of
childhood and the growth spurt:

``` r

a <- auc(fitg, from = c(2, 8), to = c(18, 15))
a
#> Areas under the curves between the times [from,to]:
#> 
#>  [2,18]   SE [8,15]   SE
#>    2204 2.26   1048 1.22
coef(a) / c(16, 7)
#>   [2,18]   [8,15] 
#> 137.7513 149.7409
```

The integral is computed by Gauss-Legendre quadrature, with the interval
split at the kinks of the curve (the threshold $`b_4`$ of a truncated
curve, the start and end of the beta curve, time 0 for the curves on
positive times) and at the times the curve reaches several fractions of
its asymptote, so that it is accurate to far below the standard error.
Its gradient with respect to the parameters is that of the same
quadrature, by automatic differentiation in the TMB template, and gives
the standard error by the delta method. A truncated curve is zero up to
its threshold, and the Chapman-Richards and Korf curves include their
intercept $`b_4`$ in the area. The area is linear in the asymptote
$`b_1`$ (and in the adult height of the Preece-Baines curve), so that
its profile likelihood interval is computed by $`b_1`$;
`method = "boot"` gives bootstrap intervals, as for
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).

``` r

confint(a, method = "profile")
#>           2.5 %   97.5 %
#> [2,18] 2199.580 2208.457
#> [8,15] 1045.791 1050.578
```

With two or more categorical covariates and neither `newdata` nor
`curves`,
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
estimate the curve of every combination of their levels.
[`summary()`](https://rdrr.io/r/base/summary.html) then gives the
estimates as intercepts and contrasts, and
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the levels of each covariate averaged over the others, its main
effects. As the times, rates and areas depend on the parameters
nonlinearly, they have interactions also in a model without
interactions: often significant, as they are estimated precisely, and
too small to matter. They are estimated in any case, but shown and
tested only with `pinteractions = TRUE`, which gives them in
[`summary()`](https://rdrr.io/r/base/summary.html) and makes
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compare all the curves and test the two-way interactions. The time of
the maximum growth rate is often the timing parameter $`b_2`$ itself, so
its interactions are exactly zero, with an NA test, in a model without
interactions on $`b_2`$.

`newdata`, `random` and `curves` work as for
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md):
the areas of the population curves of covariates, of fitted groups with
their predicted random effects, or of new groups with the variance of
the random effects added to their standard errors (`random = TRUE`).

## Timing and maximum growth rates of boys and girls

Covariates on all five parameters give a curve for each sex, and random
effects of the children on the adult height, the middle of puberty and
the rate during puberty a curve for each child. The default starting
values are those of the pooled data, with the contrasts of the girls
zero;
[`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
shows them, and `start` takes other values, one for each coefficient in
this order:

``` r

fitre <- gcTMB(Height ~ Age, fform = b1 + b2 + b3 + b4 + b5 ~ Sex, rform = b1 + b2 + b5 ~ 1 | ID,
               data = berkeley, model = "preecebaines", control = list(restart = TRUE))
#> Warning: the optimiser did not converge: false convergence (8): the optimiser
#> could not make further progress although the gradient is not close to zero,
#> often from a likelihood that is very flat in some direction or not smooth; the
#> fit may still be at the maximum; see the section "Messages of the optimiser" of
#> ?converged. Fix: control=list(restart=TRUE) shows whether the fit is at the
#> maximum all the same; otherwise try other starting values (start, or a grid
#> search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large
#> scale, covariates on similar scales, or a simpler model (see the weakest
#> direction in summary(fit)).
summary(fitre)
#> Call:
#> gcTMB(form = Height ~ Age, fform = b1 + b2 + b3 + b4 + b5 ~ Sex, 
#>     rform = b1 + b2 + b5 ~ 1 | ID, data = berkeley, model = "preecebaines", 
#>     control = list(restart = TRUE))
#> 
#> Model:  preecebaines
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 3801, groups: ID 136
#> Log-likelihood: -8820 (df = 17), AIC: 17674, BIC: 17780
#> 
#> Coefficients:
#>                  Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept)  1.850e+02  3.829e-01 483.094  < 2e-16 ***
#> b1:Sexfemale   -1.548e+01  4.962e-01 -31.186  < 2e-16 ***
#> ---------------------------------------------------------
#> b2:(Intercept)  1.480e+01  2.108e-01  70.203  < 2e-16 ***
#> b2:Sexfemale   -2.268e+00  2.958e-01  -7.666 1.77e-14 ***
#> ---------------------------------------------------------
#> b3:(Intercept)  1.688e+02  2.262e-01 746.169  < 2e-16 ***
#> b3:Sexfemale   -1.368e+01  3.335e-01 -41.014  < 2e-16 ***
#> ---------------------------------------------------------
#> b4:(Intercept)  8.631e-02  9.322e-04  92.585  < 2e-16 ***
#> b4:Sexfemale    1.575e-02  1.584e-03   9.940  < 2e-16 ***
#> ---------------------------------------------------------
#> b5:(Intercept)  6.079e-01  2.041e-02  29.786  < 2e-16 ***
#> b5:Sexfemale    1.405e-02  2.826e-02   0.497    0.619    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> Unadjusted Wald tests; tests of the differences between curves adjusted for their number: partest().
#> 
#> Random effects:
#>  Groups Name Std.Dev. Corr       
#>  ID     b1   2.20                
#>         b2   1.65     -0.96      
#>         b5   0.12     0.43  -0.52
#> 
#> Residual standard deviation: 2.087
#> 
#> Optimiser: false convergence (8), maximum absolute gradient 0.006
#> Warning: the optimiser did not converge: false convergence (8).
#> Fix: control=list(restart=TRUE) shows whether the fit is at the maximum all the same; otherwise try other starting values (start, or a grid search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large scale, covariates on similar scales, or a simpler model (see the weakest direction in summary(fit)).
#> The Hessian passed, but its weakest direction (eigenvalue 0.0093 of the Hessian scaled to a unit diagonal) is the likeliest cause of the message of the optimiser:
#>   b1:(Intercept) (+0.62), b1:Sexfemale (-0.56), b2:(Intercept) (-0.33), b2:Sexfemale (+0.33)
converged(fitre)
#> [1] TRUE
```

With 17 parameters and strongly correlated random effects, the fit needs
`control = list(restart = TRUE)` to converge (see the overview
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md)).

[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
with `newdata` give the times and rates of the curves of each row, here
the population curves of the sexes (`random = FALSE`):

``` r

sexes <- data.frame(Sex = c("male", "female"))
timeto(fitre, level = c(90, 99), newdata = sexes, random = FALSE)
#> Times to reach the percentages of the asymptote:
#> 
#>  Sex     90%    SE  99%    SE
#>  male   14.4 0.162 19.4 0.290
#>  female 12.1 0.150 16.9 0.268
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
maxrate(fitre, newdata = sexes)
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and fraction of the asymptote reached at tmax (fraction):
#> 
#>  Sex    tmax    SE rate    SE fraction     SE
#>  male     13 0.199 6.33 0.172    0.855 0.0047
#>  female   10 0.310 6.22 0.147    0.828 0.0107
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
```

The girls reach the middle of puberty, the peak of their growth spurt
and their adult height about two years earlier than the boys.
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares a parameter between the rows of `newdata` by Wald tests, here
the middle of puberty $`b_2`$:

``` r

partest(fitre, newdata = sexes, parm = "b2", adjust = "none")
#> Differences to the reference of b2 (location in time):
#> 
#> Reference: Sex=male (estimate 14.8, 95% CI 14.38 to 15.21)
#>  contrast              estimate    SE z.ratio lower.CL upper.CL p.value
#>  Sex=female - Sex=male    -2.27 0.296   -7.67    -2.85    -1.69  <.0001
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> P value adjustment: none.
```

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the areas under the curves of the sexes within each interval,
as it compares times and rates, here as ratios (`ratio = TRUE`):

``` r

asex <- auc(fitre, from = c(2, 8), to = c(18, 15), newdata = sexes)
asex
#> Areas under the curves between the times [from,to]:
#> 
#>  Sex    [2,18]   SE [8,15]   SE
#>  male     2228 11.0   1042 5.64
#>  female   2188 10.8   1038 6.19
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
partest(asex, ratio = TRUE, adjust = "none")
#> Differences to the reference of the areas under the curves between the times [from,to]:
#> 
#> interval = [2,18]:
#> Reference: Sex=male (estimate 2228, 95% CI 2206 to 2249)
#>  contrast              estimate      SE z.ratio ratio lower.CL upper.CL p.value
#>  Sex=female - Sex=male  -0.0179 0.00698   -2.57 0.982    0.969    0.996  0.0103
#> 
#> interval = [8,15]:
#> Reference: Sex=male (estimate 1042, 95% CI 1031 to 1053)
#>  contrast              estimate      SE z.ratio ratio lower.CL upper.CL p.value
#>  Sex=female - Sex=male -0.00358 0.00805  -0.445 0.996    0.981     1.01  0.6563
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald z tests.
#> Confidence level used: 0.95.
#> P value adjustment: none.
```

The height and the growth rate of the population curves of the sexes,
with their 95% pointwise confidence intervals.
[`predict()`](https://rdrr.io/r/stats/predict.html) with `deriv = 1`
gives the growth rate, the derivative of the curve in time, exactly by
automatic differentiation, with its standard error by the delta method
(`deriv = 2` gives the derivative of the growth rate):

``` r

nd <- merge(sexes, ages)
h <- predict(fitre, newdata = nd, random = FALSE, interval = "confidence")
r <- predict(fitre, newdata = nd, random = FALSE, deriv = 1, interval = "confidence")
curves <- rbind(data.frame(nd[, c("Sex", "Age")], h[c("fit", "lwr", "upr")], panel = "Height (cm)"),
                data.frame(nd[, c("Sex", "Age")], r[c("fit", "lwr", "upr")], panel = "Growth rate (cm/year)"))
ggplot(curves, aes(x = Age, y = fit, colour = Sex, fill = Sex)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line() +
  scale_fill_gcTMB() +
  facet_wrap(~ panel, scales = "free_y") +
  scale_colour_gcTMB() +
  labs(x = "Age (years)", y = NULL, colour = "Sex") +
  theme_gcTMB()
```

![](timing-rates_files/figure-html/unnamed-chunk-11-1.png)

### Effects on the maximum growth rate

With `b1type = "rate"`, $`b_1`$ is the maximum growth rate of the curve
instead of its asymptote (see *The maximum growth rate as a parameter*
in the vignette *Growth models and their parameters*), so that
covariates on $`b_1`$ are effects on the maximum growth rate. This needs
a curve whose maximum growth rate is proportional to $`b_1`$, which is
not the case for the Preece-Baines curve. The growth spurt alone, from 8
years on, is a sigmoid curve above the height reached before it, as the
Chapman-Richards curve with the intercept $`b_4`$ estimated; with
`b1type = "rate"` and the log link, $`b_1`$ is the peak height velocity,
and the effect of the sex a ratio of the rates. Each child has random
effects on the peak height velocity, on the rate $`b_2`$, which together
with the shape $`b_3`$ sets the timing of the spurt, $`\log(b_3)/b_2`$,
and on the height before the spurt. The spurt is close to a Gompertz
curve, the limit of a large shape $`b_3`$, here about 90; the log link
of $`b_3`$ and a restart of the optimiser from the estimates
(`control = list(restart = TRUE)`) let the optimiser converge there:

``` r

spurt <- subset(BerkeleyGrowth, Age >= 8 & !is.na(Height))
fitrr <- gcTMB(Height ~ Age, fform = b1 + b2 + b4 ~ Sex, rform = b1 + b2 + b4 ~ 1 | ID, data = spurt,
               model = "chapmanrichards", start = c(b4 = 120), fix = c(b4 = FALSE), b1type = "rate",
               link = c(b1 = "log", b3 = "log"), control = list(restart = TRUE))
#> Warning: the optimiser did not converge: false convergence (8): the optimiser
#> could not make further progress although the gradient is not close to zero,
#> often from a likelihood that is very flat in some direction or not smooth; the
#> fit may still be at the maximum; see the section "Messages of the optimiser" of
#> ?converged. Fix: control=list(restart=TRUE) shows whether the fit is at the
#> maximum all the same; otherwise try other starting values (start, or a grid
#> search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large
#> scale, covariates on similar scales, or a simpler model (see the weakest
#> direction in summary(fit)).
summary(fitrr)
#> Call:
#> gcTMB(form = Height ~ Age, fform = b1 + b2 + b4 ~ Sex, rform = b1 + 
#>     b2 + b4 ~ 1 | ID, data = spurt, start = c(b4 = 120), fix = c(b4 = FALSE), 
#>     model = "chapmanrichards", link = c(b1 = "log", b3 = "log"), 
#>     b1type = "rate", control = list(restart = TRUE))
#> 
#> Model:  chapmanrichards; b1 is the maximum growth rate
#> Family: gaussian, log link for b1, log link for b3, identity link for the other parameters
#> 
#> Number of observations: 2985, groups: ID 136
#> Log-likelihood: -6298 (df = 14), AIC: 12625, BIC: 12709
#> 
#> Coefficients:
#>                  Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept)   2.007186   0.014296 140.404   <2e-16 ***
#> b1:Sexfemale    -0.002927   0.020022  -0.146    0.884    
#> ---------------------------------------------------------
#> b2:(Intercept)   0.381010   0.005656  67.360   <2e-16 ***
#> b2:Sexfemale     0.072460   0.005456  13.281   <2e-16 ***
#> ---------------------------------------------------------
#> b3:(Intercept)   4.477681   0.052745  84.893   <2e-16 ***
#> ---------------------------------------------------------
#> b4:(Intercept) 131.815353   0.598137 220.376   <2e-16 ***
#> b4:Sexfemale    -7.368564   0.835741  -8.817   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> Unadjusted Wald tests; tests of the differences between curves adjusted for their number: partest().
#> The coefficients of b1, b3 are on the log scale.
#> 
#> Random effects:
#>  Groups Name Std.Dev. Corr      
#>  ID     b1   0.11               
#>         b2   0.03     0.78      
#>         b4   4.57     0.03 -0.17
#> 
#> Residual standard deviation: 1.57
#> 
#> Optimiser: false convergence (8), maximum absolute gradient 0.0014
#> Warning: the optimiser did not converge: false convergence (8).
#> Fix: control=list(restart=TRUE) shows whether the fit is at the maximum all the same; otherwise try other starting values (start, or a grid search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large scale, covariates on similar scales, or a simpler model (see the weakest direction in summary(fit)).
#> The Hessian passed, but its weakest direction (eigenvalue 0.045 of the Hessian scaled to a unit diagonal) is the likeliest cause of the message of the optimiser:
#>   b2:(Intercept) (+0.69), b1:(Intercept) (+0.41), b3:(Intercept) (+0.36), b1:Sexfemale (-0.33), b2:Sexfemale (-0.31)
maxrate(fitrr, newdata = sexes)
#> Time of the maximum growth rate (tmax), maximum growth rate (rate) and fraction of the asymptote reached at tmax (fraction):
#> 
#>  Sex     tmax    SE rate    SE fraction       SE
#>  male   11.75 0.120 7.44 0.106    0.366 0.000111
#>  female  9.87 0.088 7.42 0.107    0.366 0.000111
#> 
#> Population curves of the covariates: the standard errors are the precision of the estimates.
```

Whether boys and girls have the same peak height velocity is a
likelihood ratio test of the models with and without the sex effect on
$`b_1`$, keeping those on $`b_2`$ and $`b_4`$:

``` r

fitrr0 <- gcTMB(Height ~ Age, fform = b2 + b4 ~ Sex, rform = b1 + b2 + b4 ~ 1 | ID, data = spurt,
                model = "chapmanrichards", start = c(b4 = 120), fix = c(b4 = FALSE), b1type = "rate",
                link = c(b1 = "log", b3 = "log"), control = list(restart = TRUE))
#> Warning: first round of fitting: NA/NaN function evaluation
#> Warning: second round of fitting: the restart did not give the warning of the
#> first round: "NA/NaN function evaluation"
anova(fitrr0, fitrr)
#> Likelihood ratio tests of gcTMB models
#> 
#>        npar   AIC   BIC  logLik deviance       LR Df Pr(>LR)
#> fitrr0   13 12623 12701 -6298.3    12597                    
#> fitrr    14 12625 12709 -6298.3    12597 0.021342  1  0.8839
```

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the maximum growth rates between the rows of `newdata` by Wald
tests (see
[`?partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
for the contrasts and the adjustment for multiple comparisons). With two
sexes there is a single difference, girls against boys, shown here
without adjustment; with the log link, the differences are log ratios of
the rates, and the ratios are given as well.

``` r

partest(fitrr, newdata = sexes, adjust = "none")
#> Differences to the reference of b1 (maximum growth rate) on the scale of its log link:
#> 
#> Reference: Sex=male (estimate 7.442, 95% CI 7.237 to 7.654)
#>  contrast              estimate   SE z.ratio ratio lower.CL upper.CL p.value
#>  Sex=female - Sex=male -0.00293 0.02  -0.146 0.997    0.959     1.04  0.8838
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald z tests.
#> Confidence level used: 0.95.
#> P value adjustment: none.
```

[`predict()`](https://rdrr.io/r/stats/predict.html) with
`type = "parameters"` gives the asymptote of the population curves as
well. For the Chapman-Richards curve with an intercept, the asymptote is
the growth above the intercept $`b_4`$, here the growth during the spurt
above the height before it, about 50 cm, so that the adult height is
$`b_4`$ plus the asymptote:

``` r

pars <- predict(fitrr, newdata = sexes, type = "parameters", random = FALSE)
data.frame(Sex = sexes$Sex, peak_rate = pars[, "b1"], height_before_spurt = pars[, "b4"],
           growth_in_spurt = pars[, "asymptote"], adult_height = pars[, "b4"] + pars[, "asymptote"])
#>      Sex peak_rate height_before_spurt growth_in_spurt adult_height
#> 1   male  7.442348            131.8154        52.79488     184.6102
#> 2 female  7.420599            124.4468        44.22911     168.6759
```

The adult heights agree with the asymptotes $`b_1`$ of the Preece-Baines
curves of the sexes above.

## References

Preece, M.A. and Baines, M.J. (1978). A new family of mathematical
models describing the human growth curve. *Annals of Human Biology* 5,
1–24.
