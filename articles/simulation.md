# Simulation

This vignette covers simulation studies: simulating data from a fitted
model, refitting it, and comparing the estimates with the true
parameters, including the autocorrelation parameter and the variance
function of the residuals. The correlation structures themselves,
temporal and spatial, are described in the vignette *Correlation
structures*.

## The tumour data

The examples, except those of the autocorrelation, use the tumour
volumes of `TumourGrowth` (see
[`?TumourGrowth`](https://emilskindersoe.github.io/gcTMB/reference/TumourGrowth.md)),
measured in 66 mice; the two volumes of 0 are left out, as the lognormal
family needs a positive response.

``` r

library(gcTMB)
library(ggplot2)
tum <- subset(TumourGrowth, Volume > 0)
ggplot(tum, aes(x = Day, y = Volume, group = ID)) +
  geom_line(colour = "grey50") +
  geom_point(size = 0.8) +
  labs(x = "Day after implantation", y = expression(paste("Tumour volume (", mm^3, ")"))) +
  theme_gcTMB()
```

![](simulation_files/figure-html/unnamed-chunk-1-1.png)

## Simulation

A simulation study has four steps: fit a model to data, simulate new
data sets from the fitted model, refit the model to the simulated data,
and compare the estimates with the true parameters, the estimates of the
original fit.

### The true model

We fit the Gompertz curve, the classical model of tumour growth, with
the lognormal family, whose residuals are relative deviations from the
curve. Each mouse has a random asymptote and a random time of the
fastest growth. The asymptote has the log link, so that the random
asymptotes are relative deviations too, and the asymptote of every mouse
is positive, also of the simulated ones.

``` r

fitsim <- gcTMB(Volume ~ Day, rform = b1 + b2 ~ 1 | ID, data = tum, model = "gompertz",
                family = "lognormal", link = c(b1 = "log"))
fitsim
#> Call:
#> gcTMB(form = Volume ~ Day, rform = b1 + b2 ~ 1 | ID, data = tum, 
#>     family = "lognormal", model = "gompertz", link = c(b1 = "log"))
#> 
#> Model:  gompertz, truncated at b4 = 0
#> Family: lognormal, log link for b1, identity link for the other parameters
#> 
#> Coefficients:
#> b1:(Intercept)  b2:(Intercept)  b3:(Intercept)  
#>          8.062          29.936          14.636  
#> 
#> Random effects:
#>  Groups Name Std.Dev. Corr
#>  ID     b1   0.31         
#>         b2   3.34     0.62
#> 
#> Residual standard deviation of log(y): 0.1811
converged(fitsim)
#> [1] TRUE
```

The fitted model is the true model of the simulation. Its parameters
are:

``` r

fixef(fitsim)
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) 
#>       8.061729      29.935588      14.636114
VarCorr(fitsim)
#> $ID
#>            b1         b2
#> b1 0.09869989  0.6466872
#> b2 0.64668717 11.1326198
#> attr(,"stddev")
#>        b1        b2 
#> 0.3141654 3.3365581 
#> attr(,"correlation")
#>           b1        b2
#> b1 1.0000000 0.6169319
#> b2 0.6169319 1.0000000
#> 
#> attr(,"sc")
#> [1] 0.1811054
sigma(fitsim)
#> [1] 0.1811054
```

Other true models can be made from it with
[`update()`](https://rdrr.io/r/stats/update.html),
e.g. `update(fitsim, fixef = c("b1:(Intercept)" = log(5000)))` for a
larger asymptote, `update(fitsim, VarCorr = ...)` for other variances of
the random effects, or `update(fit, corpar = ...)` for another
autocorrelation, as below.

### Simulating new mice

We simulate 40 new mice, each measured every 3 days from day 10 to day
34. Each mouse in `newdata` is a new curve, with its own random effects
drawn from the fitted variances: `re = "new"`, the default of
[`simulate()`](https://rdrr.io/r/stats/simulate.html). `re = "fitted"`
keeps the predicted random effects of the mice in the fitted data, for
new observations of the same mice, and `re = "none"` simulates around
the population curve without random effects.

``` r

simdata <- expand.grid(Day = seq(10, 34, by = 3), ID = paste("mouse", 1:40))
simdata$Volume <- simulate(fitsim, nsim = 1, seed = 1, newdata = simdata)[[1]]
head(simdata)
#>   Day      ID    Volume
#> 1  10 mouse 1  86.25702
#> 2  13 mouse 1 177.75372
#> 3  16 mouse 1 378.81874
#> 4  19 mouse 1 353.54976
#> 5  22 mouse 1 729.85597
#> 6  25 mouse 1 918.89121
```

### Refitting the model

The same model is fitted to the simulated data.

``` r

simfit <- gcTMB(Volume ~ Day, rform = b1 + b2 ~ 1 | ID, data = simdata, model = "gompertz",
                family = "lognormal", link = c(b1 = "log"))
converged(simfit)
#> [1] TRUE
```

The 95% parametric bootstrap confidence intervals of the coefficients
and the variance parameters are compared with the true values, the
estimates of the original fit. `confint` reports the standard deviations
of the random effects and the residual standard deviation on their
natural scale, and the correlation of the random effects as a
correlation, while `coef` has the standard deviations on the log scale
and the correlation on the unconstrained scale of the optimiser,
$`r/\sqrt{1 - r^2}`$, so the true values and the estimates are
transformed in the same way. The asymptote $`b_1`$ stays on the log
scale of its link.

``` r

ci <- confint(simfit, method = "boot", nsim = 50, seed = 1)
#> Computing bootstrap confidence intervals (50 simulations) ...
natural <- function(p){
  lg <- grepl("^log_", names(p))
  p[lg] <- exp(p[lg])
  cr <- grepl("^corr_par:", names(p))
  p[cr] <- p[cr] / sqrt(1 + p[cr]^2)
  p
}
truth <- natural(coef(fitsim))
tab <- data.frame(true = truth, estimate = natural(coef(simfit)), ci,
                  covered = truth >= ci[, 1] & truth <= ci[, 2],
                  check.names = FALSE)
# the parameters are on their natural scale: drop "log_" and "_par" from their names
rownames(tab) <- sub("^corr_par", "corr", sub("^log_", "", rownames(tab)))
tab
#>                      true   estimate      2.5 %     97.5 % covered
#> b1:(Intercept)  8.0617289  8.0525820  7.8647290  8.2604130    TRUE
#> b2:(Intercept) 29.9355876 30.2603360 27.9267076 32.5785724    TRUE
#> b3:(Intercept) 14.6361144 14.5568085 13.2803698 15.7749193    TRUE
#> sd:b1|ID        0.3141654  0.2567022  0.1734711  0.3028352   FALSE
#> sd:b2|ID        3.3365581  2.4608702  1.7473972  3.0711146   FALSE
#> corr:b2,b1|ID   0.6169319  0.3089225 -0.1210938  0.5268308   FALSE
#> sigma           0.1811054  0.1811316  0.1674619  0.1981535    TRUE
```

The intervals of the coefficients and of $`\sigma`$ cover their true
values, but those of the standard deviations of the random effects and
of their correlation do not: the estimates are below the true values.
With 40 mice, the maximum likelihood estimates of the variances of the
random effects are biased downwards, and the bootstrap intervals,
simulated from the fitted model, are centred on the low estimates. Only
a full simulation study, which repeats these steps for many data sets,
can tell how often such intervals miss.

The simulated volumes and the estimated curves of the 40 mice:

``` r

grid <- expand.grid(Day = seq(7, 34, length.out = 200), ID = unique(simdata$ID))
grid$Volume <- predict(simfit, newdata = grid)
ggplot(simdata, aes(Day, Volume, group = ID)) +
  geom_line(data = grid, colour = "grey50", linewidth = 0.3) +
  geom_point(size = 0.8) +
  labs(x = "Day after implantation", y = expression(paste("Tumour volume (", mm^3, ")"))) +
  theme_gcTMB()
```

![](simulation_files/figure-html/sim-plot-1.png)

The simulated volumes are positive, and vary with the size of the
tumours, as the observed volumes do: the lognormal residual standard
deviation, 0.18 on the log scale, is a coefficient of variation of about
18%. A simulation study reproduces the fitted model, not the process
that generated the data, so its conclusions only carry over to the real
data as far as the model describes them; with the gaussian family, about
4% of the simulated volumes would be negative.

In a full simulation study, these steps are repeated for many simulated
data sets, e.g. to estimate the coverage of the confidence intervals or
to compare growth models with
[`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md),
as below for the autocorrelation.

### Recovering the autocorrelation

With a correlation structure,
[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws the
residuals of each group with the autocorrelation of the fit: within a
plant in `newdata`, ordered in time, each residual given the previous
one, $`dt`$ earlier, is normal with mean $`\rho^{dt}`$ times the
previous residual and variance $`\sigma^2 (1 - \rho^{2 dt})`$.
[`update()`](https://rdrr.io/r/stats/update.html) is designed for
simulation studies like this one: it sets some of the parameters of a
fitted model to chosen values and keeps the others, without refitting,
so that the result can serve as the true model of the simulation. Its
arguments are `fixef` for the coefficients, `VarCorr` for the covariance
matrices of the random effects, `sigma` for the residual standard
deviation, `rho` for the autocorrelation, and `varpar` for the
parameters of a variance function.

The autocorrelation examples use the heights of the faba bean plants of
`FabaHeights26` (see
[`?FabaHeights26`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights26.md)),
measured about weekly. The true model is the logistic curve with an
asymptote and a time of the fastest growth for each soil, a random
asymptote of each plant, and residuals of a plant with the
continuous-time AR(1) correlation $`\rho^{dt}`$ between measurements
$`dt`$ days apart, `corCAR1(form = ~ DAS | Plant_ID)` (see the vignette
*Correlation structures*):

``` r

fitrec <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Soil, rform = b1 ~ 1 | Plant_ID, data = FabaHeights26,
                model = "logistic", correlation = corCAR1(value = 0.8, form = ~ DAS | Plant_ID))
converged(fitrec)
#> [1] TRUE
corpars(fitrec)
#>       rho 
#> 0.9284785
```

The heights of a plant are strongly autocorrelated, $`\rho = 0.93`$ per
day, a correlation of 0.59 between measurements a week apart. For the
simulations, $`\rho`$ is set to 0.8 with
[`update()`](https://rdrr.io/r/stats/update.html), a correlation of
$`0.8^{7} \approx 0.21`$ a week apart, and all other parameters keep
their estimates:

``` r

rho0 <- 0.8
fitcar <- update(fitrec, corpar = rho0)
```

[`update()`](https://rdrr.io/r/stats/update.html) changes $`\rho`$ and
nothing else, so the other parameters are those estimated together with
$`\rho = 0.93`$. Alternatively,
[`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
fits the model again with $`\rho`$ fixed at 0.8,
`corCAR1(value = 0.8, fixed = TRUE)`, and estimates the other parameters
given $`\rho = 0.8`$. This is the way to go when the true model should
fit the data as well as possible with the chosen $`\rho`$, and it has
the higher log-likelihood;
[`update()`](https://rdrr.io/r/stats/update.html) is the way to go when
only $`\rho`$ should differ from the fitted model, e.g. to compare
simulations with different autocorrelations and otherwise the same
parameters.

``` r

fitfix <- refit(fitrec, correlation = corCAR1(value = rho0, form = ~ DAS | Plant_ID, fixed = TRUE))
pars <- function(f) c(fixef(f)[c("b1:(Intercept)", "b2:(Intercept)", "b3:(Intercept)")],
                      sigma = sigma(f), corpars(f), logLik = as.numeric(logLik(f)))
rbind(estimated = pars(fitrec), updated = pars(fitcar), refitted = pars(fitfix))
#>           b1:(Intercept) b2:(Intercept) b3:(Intercept)    sigma       rho
#> estimated       78.74955       59.90849       8.181751 5.244146 0.9284785
#> updated         78.74955       59.90849       8.181751 5.244146 0.8000000
#> refitted        78.58882       59.64329       8.139104 4.593951 0.8000000
#>              logLik
#> estimated -12869.02
#> updated   -13258.43
#> refitted  -13189.39
```

We simulate from the updated model: 50 data sets of 10 new plants on
each soil, measured on the days of `FabaHeights26`. We fit the model to
each data set, now with $`\rho`$ estimated.
[`confint()`](https://rdrr.io/r/stats/confint.html) computes the Wald
interval of $`\rho`$ on the logit scale and transforms it back.

``` r

days <- sort(unique(FabaHeights26$DAS))
design <- expand.grid(DAS = days, rep = 1:10, Soil = c("Loamy", "Sandy"))
design$Plant_ID <- interaction(design$rep, design$Soil, drop = TRUE)
sims <- simulate(fitcar, nsim = 50, seed = 1, newdata = design)
carsim <- do.call(rbind, lapply(sims, function(y){
  dat <- cbind(design, Height = y)
  f1 <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Soil, rform = b1 ~ 1 | Plant_ID, data = dat,
              model = "logistic", correlation = corCAR1(value = 0.9, form = ~ DAS | Plant_ID))
  ci <- confint(f1, parm = "cor_par:CAR1", method = "wald")
  data.frame(rho = corpars(f1)[["rho"]], lower = ci[1], upper = ci[2],
             covered = ci[1] <= rho0 & rho0 <= ci[2])
}))
```

The means of the estimates of $`\rho`$ and of the bounds of their 95%
Wald intervals, and the coverage of the intervals, against the true
value 0.8:

``` r

colMeans(carsim[, c("rho", "lower", "upper", "covered")])
#>       rho     lower     upper   covered 
#> 0.7905577 0.6938664 0.8634358 0.9600000
```

``` r

ggplot(carsim, aes(x = rho)) +
  geom_histogram(bins = 10, fill = "grey70", colour = "grey30") +
  geom_vline(xintercept = rho0, colour = gcTMBpalette(7)[7]) +
  labs(x = expression(paste("Estimate of ", rho)), y = "Simulations") +
  theme_gcTMB()
```

![](simulation_files/figure-html/sim-carplot-1.png)

### The semivariogram with and without the autocorrelation

The semivariogram of the residuals (see the vignette *Correlation
structures*) shows what a missed autocorrelation looks like. We simulate
one data set of 40 new plants on each soil with a stronger
autocorrelation, $`\rho = 0.95`$ per day, a correlation of
$`0.95^{7} \approx 0.7`$ between measurements a week apart, and fit the
model to it without and with the correlation structure:

``` r

design40 <- expand.grid(DAS = days, rep = 1:40, Soil = c("Loamy", "Sandy"))
design40$Plant_ID <- interaction(design40$rep, design40$Soil, drop = TRUE)
dat95 <- cbind(design40, Height = simulate(update(fitrec, corpar = 0.95), nsim = 1, seed = 2,
                                           newdata = design40)[[1]])
fitind <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Soil, rform = b1 ~ 1 | Plant_ID, data = dat95,
                model = "logistic")
fitar <- refit(fitind, correlation = corCAR1(value = 0.9, form = ~ DAS | Plant_ID))
corpars(fitar)
#>       rho 
#> 0.9504681
AIC(fitind, fitar)
#>        df      AIC
#> fitind  7 6901.526
#> fitar   8 6417.041
```

Without the correlation structure, the semivariogram of the residuals is
far below 1 at short time differences: residuals of a plant a week apart
are much more alike than independent residuals. It rises with the time
difference, as the correlation fades, and levels off slightly above 1,
as the random asymptote takes up the average deviation of each plant, so
that its residuals far apart are slightly negatively correlated. This is
the pattern of an autocorrelation that the model misses:

``` r

plot(fitind, type = "correlation")
```

![](simulation_files/figure-html/sim-vgind-1.png)

With the correlation structure, the semivariogram of the fitted
structure, $`1 - \rho^{d}`$, follows the points of the Pearson
residuals, and the semivariogram of the normalized residuals,
decorrelated by the fitted structure, is flat at 1: the structure
describes the autocorrelation. The Pearson residuals far apart lie below
the curve, as the random asymptote takes up part of the late deviations
of each plant.

``` r

plot(fitar, type = "correlation")
```

![](simulation_files/figure-html/sim-vgar-1.png)

### A wrong autocorrelation parameter

A correlation structure of the right form with a wrong parameter shows
in the semivariogram too. We fix $`\rho`$ (`fixed = TRUE`) at a value
too weak, 0.8 per day ($`0.8^{7} \approx 0.21`$ a week apart), and at
one too strong, 0.99 per day ($`0.99^{7} \approx 0.93`$), where the
estimate above is 0.95:

``` r

fitlo <- refit(fitind, correlation = corCAR1(value = 0.8, form = ~ DAS | Plant_ID, fixed = TRUE))
fithi <- refit(fitind, correlation = corCAR1(value = 0.99, form = ~ DAS | Plant_ID, fixed = TRUE))
AIC(fitind, fitar, fitlo, fithi)
#>        df      AIC
#> fitind  7 6901.526
#> fitar   8 6417.041
#> fitlo   7 6677.182
#> fithi   7 6501.881
```

With $`\rho`$ too weak, the fitted semivariogram rises to 1 within about
20 days, above the points of the Pearson residuals, and the normalized
residuals are still below 1 at short time differences: the structure
removes only part of the autocorrelation, and the rest shows as in the
fit without it.

``` r

plot(fitlo, type = "correlation")
```

![](simulation_files/figure-html/sim-vglo-1.png)

With $`\rho`$ too strong, the fitted semivariogram lies far above the
points beyond the first weeks, and the normalized residuals are above 1
at short time differences: the structure removes more correlation than
there is, so that the normalized residuals of consecutive measurements
are negatively correlated. The residual standard deviation is estimated
at 11 instead of 5.2, and the Pearson residuals, divided by it, level
off far below 1.

``` r

plot(fithi, type = "correlation")
```

![](simulation_files/figure-html/sim-vghi-1.png)

The autocorrelation also changes the standard errors of the fixed
effects. Without the correlation structure, or with $`\rho`$ too weak,
the standard error of the time of the fastest growth $`b_2`$ is much
smaller than with the estimated $`\rho`$: the model treats the heights
of a plant as more independent information than they are, and its
intervals are too narrow. With $`\rho`$ too strong, the standard errors
are larger:

``` r

se <- function(f) sqrt(diag(vcov(f)))[c("b1:(Intercept)", "b2:(Intercept)")]
rbind(none = se(fitind), estimated = se(fitar), "rho = 0.8" = se(fitlo), "rho = 0.99" = se(fithi))
#>            b1:(Intercept) b2:(Intercept)
#> none             2.141588      0.1832267
#> estimated        2.140275      0.3161721
#> rho = 0.8        2.137771      0.2032969
#> rho = 0.99       2.249909      0.3730815
```

A weaker autocorrelation lowers the semivariogram less, and with
measurements far apart compared with the range of the correlation the
plot is close to flat even when the fits recover $`\rho`$: a
semivariogram shows strong autocorrelation at a glance, while a weak one
is better judged by the likelihood ratio test or the AIC of the fits
with and without it.

### Recovering a variance function

A variance function (see
[`?varFunc`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
and the vignette *Variance functions*) makes the residual standard
deviation depend on a covariate, here on the fitted curve: with
`variance = varPower()`, the standard deviation of $`\log(y)`$ is
$`\sigma f(t)^\delta`$. A negative power $`\delta`$ makes the small
tumours relatively more variable than the large ones. We fit it to the
volumes; the fit needs `control = list(restart = TRUE)` to converge (see
the overview
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md)):

``` r

fitvar <- gcTMB(Volume ~ Day, rform = b1 + b2 ~ 1 | ID, data = tum, model = "gompertz",
                family = "lognormal", link = c(b1 = "log"), variance = varPower(),
                control = list(restart = TRUE))
converged(fitvar)
#> [1] TRUE
varpars(fitvar)
#>      power 
#> -0.3165323
AIC(fitsim, fitvar)
#>        df      AIC
#> fitsim  7 7182.963
#> fitvar  8 7118.730
```

The power is negative because it acts on the scale of $`\log(y)`$, where
the standard deviation is about the coefficient of variation: the
relative deviations of the volumes from the curve are larger for small
tumours than for large ones. On the original scale, the standard
deviation still grows with the volume, about as $`f(t)^{1 + \delta}`$;
the same model with the gaussian family estimates a power of about 0.74.

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws the
residuals with the standard deviation of the variance function at each
simulated curve. The true model sets the power to $`\delta = -0.3`$ with
[`update()`](https://rdrr.io/r/stats/update.html) and keeps the other
estimates:

``` r

delta0 <- -0.3
fitvartrue <- update(fitvar, varpar = c(power = delta0))
```

We simulate 50 data sets of 30 new mice, each measured every 3 days from
day 10 to day 34, and fit the model to each, with the power estimated:

``` r

design <- expand.grid(Day = seq(10, 34, by = 3), ID = paste("mouse", 1:30))
sims <- simulate(fitvartrue, nsim = 50, seed = 1, newdata = design)
varsim <- do.call(rbind, lapply(sims, function(y){
  dat <- cbind(design, Volume = y)
  f1 <- gcTMB(Volume ~ Day, rform = b1 + b2 ~ 1 | ID, data = dat, model = "gompertz",
              family = "lognormal", link = c(b1 = "log"), variance = varPower(),
              control = list(restart = TRUE))
  ci <- confint(f1, parm = "var_par:power", method = "wald")
  data.frame(power = varpars(f1)[["power"]], lower = ci[1], upper = ci[2],
             covered = ci[1] <= delta0 & delta0 <= ci[2], converged = converged(f1))
}))
```

The means of the estimates of $`\delta`$ and of the bounds of their 95%
Wald intervals, the coverage of the intervals, against the true value
$`-0.3`$, and the fraction of the fits that converged:

``` r

colMeans(varsim[, c("power", "lower", "upper", "covered", "converged")])
#>      power      lower      upper    covered  converged 
#> -0.2956559 -0.3880632 -0.2032486  0.9600000  1.0000000
```

``` r

ggplot(varsim, aes(x = power)) +
  geom_histogram(bins = 10, fill = "grey70", colour = "grey30") +
  geom_vline(xintercept = delta0, colour = gcTMBpalette(7)[7]) +
  labs(x = expression(paste("Estimate of ", delta)), y = "Simulations") +
  theme_gcTMB()
```

![](simulation_files/figure-html/sim-varplot-1.png)
