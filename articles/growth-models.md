# Growth models and their parameters

The package gcTMB fits growth curves over time using the Template Model
Builder (TMB) framework. The curves can depend on covariates, have
random effects (e.g. for repeated measurements of the same individuals),
and the response can follow a range of distributions.

This vignette introduces the growth models and the meaning of their
parameters, fits them to the heights of faba bean plants with confidence
intervals, and adds treatment effects. The other vignettes cover fixed
and random effects, the timing and maximum growth rates, correlation
structures, and simulation; the guide
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md)
gives a short overview of all the features.

## Growth models

The logistic, Gompertz, Hill, Weibull, beta, normal and gamma curves are
sigmoid growth curves, often used in agronomy and ecology, e.g. for the
growth of plants and crops over a season. The Chapman-Richards and Korf
curves are height-diameter models, common in forestry, and the
Preece-Baines curve is a model of human growth in height. All models but
the linear one are functions $`f(t)`$ of time, increasing from 0 (or
from an intercept) towards the asymptote $`b_1`$, e.g. the logistic
curve $`f(t) = b_1/(1 + \exp(-(t - b_2)/b_3))`$. The variable on the
x-axis need not be time: it can be any variable along which the response
grows towards an asymptote, e.g. the diameter of trees in a
height-diameter model; we write $`t`$ throughout.

- $`b_1`$ is the asymptote, the response approached at late times,
- $`b_2`$ is the time of the maximum growth rate, the inflection point
  of the curve (logistic, Gompertz, Weibull, beta, normal, gamma), the
  time of half the asymptote (Hill), or the middle of puberty
  (Preece-Baines),
- $`b_3`$ is the scale of the curve on the time axis (logistic,
  Gompertz, normal), its slope on the log time axis (Hill), its shape
  (Weibull, gamma), the end of growth (beta), or the height in the
  middle of puberty (Preece-Baines).

The height-diameter models of forestry keep the parameters usual there:
the Chapman-Richards curve has the rate $`b_2`$ and the shape $`b_3`$,
and the Korf curve a coefficient $`b_2`$ and a shape $`b_3`$ (see
below).

The parameter $`b_4`$ is the threshold of truncated curves, the start of
growth of the beta curve, the intercept of the Chapman-Richards and Korf
curves, or the rate of growth before puberty (Preece-Baines), and
$`b_5`$ the asymmetry of the curve or the rate of growth during puberty
(Preece-Baines) (all below).

#### logistic

``` math
 f(t) = \frac{b_1}{1 + \exp\left(-\frac{t - b_2}{b_3}\right)} 
```

The curve is symmetric around $`b_2`$, where it reaches half of its
asymptote and grows fastest.

#### gompertz

``` math
 f(t) = b_1 \exp\left(-\exp\left(-\frac{t - b_2}{b_3}\right)\right) 
```

The curve reaches $`\mathrm{e}^{-1} \approx 37\%`$ of its asymptote at
$`b_2`$, and approaches the asymptote more slowly than it leaves zero.
The maximum growth rate is $`b_1 / (\mathrm{e}^1 b_3)`$.

#### hill

``` math
 f(t) = \frac{b_1}{1 + (b_2 / t)^{b_3}} 
```

A logistic curve in $`\log t`$,
$`f(t) = b_1/(1 + \exp(-b_3 (\log t - \log b_2)))`$, for positive times;
it reaches half of its asymptote at $`b_2`$.

#### weibull

``` math
 f(t) = b_1 \left(1 - \exp\left(-\frac{b_3 - 1}{b_3} \left(\frac{t}{b_2}\right)^{b_3}\right)\right) 
```

For positive times, with the shape $`b_3 > 1`$; parameterised so that
$`b_2`$ is the inflection point, the time of the maximum growth rate.

#### beta

``` math
 f(t) = b_1 \left(1 + \frac{b_3 - t}{b_3 - b_2}\right) \left(\frac{t - b_4}{b_3 - b_4}\right)^{\frac{b_3 - b_4}{b_3 - b_2}} 
```

for $`b_4 < t < 2 b_3 - b_2`$, and zero otherwise. This is the beta
growth function of Yin et al. (2003), in their notation the maximum
$`b_1 = w_{\max}`$, the time of the maximum growth rate $`b_2 = t_m`$,
the end of growth $`b_3 = t_e`$ and the start of growth $`b_4 = t_b`$,
with $`b_4 < b_2 < b_3`$. The curve rises from zero at $`b_4`$ to its
maximum $`b_1`$ at $`b_3`$, where its slope is zero, and falls back to
zero at $`2 b_3 - b_2`$ (the dashed line of their Figure 1A), e.g. for
biomass that is lost after maturity.

Yin et al. (2003, eqn 8) write the curve for growth that starts at
$`t = 0`$. Starting it at $`t_b`$ shifts the time axis: the curve above
is their eqn 8 with the times $`t`$, $`t_m`$ and $`t_e`$ measured from
$`t_b`$, i.e. replaced by $`t - t_b`$, $`t_m - t_b`$ and $`t_e - t_b`$.
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
use the rising part, up to $`b_3`$.

#### beta_capped

The same curve up to the end of growth $`b_3`$, and $`b_1`$ from $`b_3`$
on: the beta sigmoid growth function of Yin et al. (2003), for
determinate growth that stops at its maximum. It is the only curve that
reaches its asymptote at a finite time.

#### normal

``` math
 f(t) = b_1 \Phi\left(\frac{t - b_2}{b_3}\right) 
```

with the standard normal distribution function $`\Phi`$. The curve is
symmetric around $`b_2`$, where it reaches half of its asymptote and
grows fastest; $`b_3`$ is the standard deviation of the times of growth.

#### gamma

``` math
 f(t) = b_1 F_\Gamma\left(t;\ b_3, \frac{b_2}{b_3 - 1}\right) 
```

where $`F_\Gamma(t;\ k, \theta)`$ is the cumulative distribution
function (CDF) of the gamma distribution with shape $`k`$ and scale
$`\theta`$, here the shape $`b_3 > 1`$ and the scale $`b_2/(b_3 - 1)`$.
For positive times; parameterised so that $`b_2`$, the mode of the gamma
density, is the inflection point. The curve approaches the asymptote
more slowly than it leaves zero, the more so for a small shape $`b_3`$,
and tends to the normal curve for a large shape.

#### chapmanrichards

``` math
 f(t) = b_4 + b_1 \left(1 - \mathrm{e}^{-b_2 t}\right)^{b_3} 
```

for $`t > 0`$, and $`b_4`$ up to $`t = 0`$: the Chapman-Richards curve
of Richards (1959), in the form used for height-diameter models by
Kuželka and Marušák (2015). It grows from the intercept $`b_4`$ at
$`t = 0`$, by default the breast height of 1.3 m in a height-diameter
model of trees (`start = c(b4 = 0)` for a curve from zero);
`fix = c(b4 = FALSE)` estimates it. $`b_1`$ is the asymptote above
$`b_4`$, $`b_2 > 0`$ the rate, in units of 1/time (1/cm of diameter),
and $`b_3 > 0`$ the shape. For $`b_3 > 1`$ the curve has its inflection
point at $`\log(b_3)/b_2`$, so that a larger rate brings the growth
earlier and a larger shape later; for $`b_3 \le 1`$ it grows fastest at
$`t = 0`$, without an inflection point. The curve approaches the
asymptote more slowly than it leaves zero.

It is the Richards curve below (the logistic model with an asymmetry
$`b_5`$) with a negative asymmetry $`-1/b_3`$ and the inflection point
$`\log(b_3)/b_2`$:
$`\left(1 - \frac{1}{b_3} \exp\left(-b_2 \left(t - \frac{\log b_3}{b_2}\right)\right)\right)^{b_3} = \left(1 - \mathrm{e}^{-b_2 t}\right)^{b_3}`$.
The Richards curve with $`b_5 > 0`$ approaches zero only as
$`t \to -\infty`$, whereas the Chapman-Richards curve reaches zero at
$`t = 0`$; between the two, as the shape $`b_3`$ grows, lies the
Gompertz curve.

#### korf

``` math
 f(t) = b_4 + b_1 \exp\left(\frac{b_2}{(1 - b_3) t^{b_3 - 1}}\right) 
```

for $`t > 0`$, and $`b_4`$ up to $`t = 0`$: the Korf curve, as written
by Kuželka and Marušák (2015). $`b_1`$ is the asymptote above the
intercept $`b_4`$, by default the breast height of 1.3 m, $`b_2 > 0`$ a
coefficient that sets how late the curve grows, and $`b_4`$ the
intercept as for the Chapman-Richards curve.

The shape $`b_3 > 1`$ sets the proportion of the asymptote reached at
the inflection point, $`\mathrm{e}^{-b_3/(b_3 - 1)}`$, about 14% for
$`b_3 = 2`$, less for a shape close to 1, and up to
$`\mathrm{e}^{-1} \approx 37\%`$ for a large one, which makes the Korf
curve as flexible as the Chapman-Richards curve. The inflection point is
at $`t = (b_2/b_3)^{1/(b_3 - 1)}`$, $`b_2/2`$ for $`b_3 = 2`$. The curve
leaves $`b_4`$ very flat at small $`t`$ and approaches the asymptote
slowly, as a power of $`1/t`$.

#### preecebaines

``` math
 f(t) = b_1 - \frac{2 (b_1 - b_3)}{\exp(b_4 (t - b_2)) + \exp(b_5 (t - b_2))} 
```

Model 1 of Preece and Baines (1978) for human growth in height: the
adult height $`b_1`$, the age $`b_2`$ in the middle of puberty, the
height $`b_3`$ at that age, and the rates $`b_4`$ and $`b_5`$ of growth
before and during puberty, $`0 < b_4 < b_5`$; the rates $`b_4`$ and
$`b_5`$ are estimated by default. Unlike the other curves, it does not
grow from zero: its growth rate is highest in early childhood and falls
until the take-off of the pubertal growth spurt, rises to the peak
height velocity, and then falls to zero at the adult height. It is never
truncated.
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
gives the peak of the pubertal spurt, and
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
the ages at which a percentage of the adult height $`b_1`$ is reached;
`b1type = "rate"` is not available, as the growth rate is proportional
to $`b_1 - b_3`$ rather than to $`b_1`$.

#### linear

``` math
 f(t) = b_1 t + b_2 
```

A straight line with slope $`b_1`$ and intercept $`b_2`$, for comparison
with the growth curves. It has no asymptote, does not use $`b_3`$ to
$`b_5`$, and is not truncated.
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
gives the times at which it reaches given responses
(`type = "absolute"`), and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
its constant growth rate $`b_1`$.

#### Truncation at a threshold

By default, a curve $`f(t)`$ above is truncated at a threshold time
$`b_4`$, shifted down to zero at $`b_4`$ and rescaled to keep the
asymptote $`b_1`$:

``` math
 f_{b_4}(t) = b_1 \frac{f(t) - f(b_4)}{b_1 - f(b_4)} \quad \text{for } t > b_4, 
```

and $`f_{b_4}(t) = 0`$ up to $`b_4`$, e.g. before the emergence of the
plants or the first pods. $`b_2`$ and $`b_3`$ keep their meaning for the
curve without truncation. By default $`b_4`$ is fixed at 0, so that the
curve starts at zero at $`t = 0`$, e.g. at sowing; `fix = c(b4 = FALSE)`
estimates it, and `truncated = FALSE` gives the curves without
truncation. The Hill and Weibull curves are zero up to $`t = 0`$ anyway,
so a threshold at or below 0 does not change them. The beta and
beta_capped curves belong to the sigmoid curves above, but are never
truncated, as they need no truncation: the start of growth, which the
truncation at $`b_4`$ adds to the other sigmoid curves, is already
modelled in the beta function, which is zero up to its start of growth
$`b_4`$ and grows from there. Their $`b_4`$ thus has the same meaning as
the threshold of the truncated curves, and is fixed at 0 by default as
well. The Chapman-Richards and Korf curves are never truncated either,
as their $`b_4`$ is the intercept. For the Chapman-Richards and Korf
curves, $`b_1`$ is the growth above the intercept $`b_4`$, so that the
levels of
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
in percent and the results of
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
do not depend on it, while the responses of `timeto(type = "absolute")`
include it.

#### Maximum growth rate and inflection point

For the curves without truncation and without asymmetry ($`b_5 = 1`$),
the inflection point $`t_m`$, the proportion of total growth at
inflection $`f(t_m)/b_1`$, and the maximum growth rate $`r_{\max}`$, the
slope of the curve at $`t_m`$, are:

| Model | Inflection point $`t_m`$ | Proportion of total growth at inflection $`f(t_m)/b_1`$ | Maximum growth rate $`r_{\max}`$ |
|:---|:---|:---|:---|
| logistic | $`b_2`$ | $`1/2`$ | $`\dfrac{b_1}{4 b_3}`$ |
| gompertz | $`b_2`$ | $`\mathrm{e}^{-1} \approx 0.37`$ | $`\dfrac{b_1}{\mathrm{e}^1 b_3}`$ |
| hill | $`b_2 \left(\dfrac{b_3 - 1}{b_3 + 1}\right)^{1/b_3}`$ | $`\dfrac{b_3 - 1}{2 b_3}`$ | $`\dfrac{b_1}{b_2} \dfrac{(b_3 - 1)^{1 - 1/b_3} (b_3 + 1)^{1 + 1/b_3}}{4 b_3}`$ |
| weibull | $`b_2`$ | $`1 - \mathrm{e}^{-(b_3 - 1)/b_3}`$ | $`\dfrac{b_1}{b_2} (b_3 - 1) \mathrm{e}^{-(b_3 - 1)/b_3}`$ |
| beta, beta_capped | $`b_2`$ | $`2 (1 - d)^{1/d}`$ | $`\dfrac{b_1}{b_3 - b_4} \left(1 + \dfrac{1}{d}\right) (1 - d)^{1/d - 1}`$ |
| normal | $`b_2`$ | $`1/2`$ | $`\dfrac{b_1}{\sqrt{2\pi}\, b_3}`$ |
| gamma | $`b_2`$ | $`F_\Gamma\left(b_2;\ b_3, \dfrac{b_2}{b_3 - 1}\right)`$ | $`\dfrac{b_1}{b_2} \dfrac{(b_3 - 1)^{b_3} \mathrm{e}^{-(b_3 - 1)}}{\Gamma(b_3)}`$ |
| chapmanrichards | $`\dfrac{\log b_3}{b_2}`$ | $`(1 - 1/b_3)^{b_3}`$ | $`b_1 b_2 (1 - 1/b_3)^{b_3 - 1}`$ |
| korf | $`\left(\dfrac{b_2}{b_3}\right)^{1/(b_3 - 1)}`$ | $`\mathrm{e}^{-b_3/(b_3 - 1)}`$, $`\mathrm{e}^{-2} \approx 0.14`$ for $`b_3 = 2`$ | $`\dfrac{b_1 b_3}{t_m} \mathrm{e}^{-b_3/(b_3 - 1)}`$, $`\dfrac{4 b_1 \mathrm{e}^{-2}}{b_2}`$ for $`b_3 = 2`$ |
| preecebaines | $`b_2 + \dfrac{\log w}{b_5 - b_4}`$, the pubertal peak | $`f(t_m)/b_1`$ | $`2 (b_1 - b_3) \dfrac{b_4 + b_5 w}{(1 + w)^2} w^{-b_4/(b_5 - b_4)}`$ |
| linear | none | none | $`b_1`$ at all times |

with $`d = (b_3 - b_2)/(b_3 - b_4)`$ for beta, and $`w`$ the larger root
of $`b_5^2 w^2 - (b_4^2 - 4 b_4 b_5 + b_5^2) w + b_4^2 = 0`$ for
Preece-Baines.

#### The maximum growth rate as a parameter

With `b1type = "rate"`, $`b_1`$ is the maximum growth rate $`r_{\max}`$
of the curve instead of its asymptote, and the asymptote is
$`b_1 / r_1`$, where $`r_1`$ is the maximum growth rate of the curve
with asymptote 1, from the table above; for a truncated curve, $`r_1`$
is that of the truncated curve. The curves and the likelihood are the
same as with the asymptote, but covariates and random effects on $`b_1`$
are now effects on the maximum growth rate, so that
[`anova()`](https://rdrr.io/r/stats/anova.html) tests whether the
treatments have the same maximum growth rate, and
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares it between pairs of treatments. The maximum growth rate has a
closed form for all curves with $`b_5 = 1`$, and for the logistic
(Richards) and Hill curves also with an estimated asymmetry; the
Gompertz, Weibull, normal and gamma curves need $`b_5`$ fixed at 1 with
`b1type = "rate"`.

#### Asymmetry

Each model but the beta, beta_capped, Chapman-Richards, Korf,
Preece-Baines and linear ones has an asymmetry parameter $`b_5 > 0`$,
with $`b_5 = 1`$ the curves above. By default $`b_5`$ is fixed at 1;
`fix = c(b5 = FALSE)` estimates it, and the log link,
`link = c(b5 = "log")`, keeps it positive. The truncation applies to the
asymmetric curves in the same way.

- logistic, the Richards curve:
  ``` math
   f(t) = \frac{b_1}{\left(1 + b_5 \exp\left(-\frac{t - b_2}{b_3}\right)\right)^{1/b_5}} 
  ```
  which tends to the Gompertz curve as $`b_5 \to 0`$;
- gompertz, a power of the survival function $`1 - F`$:
  ``` math
   f(t) = b_1 \left(1 - \left(1 - \exp\left(-\exp\left(-\frac{t - b_2}{b_3}\right)\right)\right)^{b_5}\right) 
  ```
  as a power of the Gompertz $`F`$ itself would only shift the curve in
  time;
- hill, the five-parameter log-logistic curve:
  ``` math
   f(t) = \frac{b_1}{\left(1 + (b_2 / t)^{b_3}\right)^{b_5}} 
  ```
- weibull, the exponentiated Weibull curve:
  ``` math
   f(t) = b_1 \left(1 - \exp\left(-\frac{b_3 - 1}{b_3} \left(\frac{t}{b_2}\right)^{b_3}\right)\right)^{b_5} 
  ```
- normal and gamma, a power of the curve relative to its asymptote:
  ``` math
   f(t) = b_1 \Phi\left(\frac{t - b_2}{b_3}\right)^{b_5}, \qquad f(t) = b_1 F_\Gamma\left(t;\ b_3, \frac{b_2}{b_3 - 1}\right)^{b_5}. 
  ```

For the Richards curve, $`b_2`$ remains the inflection point for all
$`b_5`$: $`t_m = b_2`$, where the proportion of total growth at
inflection is $`f(t_m)/b_1 = (1 + b_5)^{-1/b_5}`$, with the maximum
growth rate $`r_{\max} = \dfrac{b_1}{b_3} (1 + b_5)^{-(1 + b_5)/b_5}`$.
$`f(t_m)/b_1`$ goes from $`\mathrm{e}^{-1}`$ (Gompertz, $`b_5 \to 0`$)
through $`1/2`$ (logistic, $`b_5 = 1`$) towards 1 as $`b_5`$ grows. For
the other models with $`b_5 \neq 1`$, $`b_2`$ is the location of the
curve rather than its inflection point or the time of half the
asymptote.

## The faba bean data

The heights of the faba bean plants of `FabaHeights25` (see
[`?FabaHeights25`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights25.md)):

``` r

library(gcTMB)
library(ggplot2)
head(FabaHeights25)
#>   Tube_ID Treatment       Date DAS Height DASfact Plant_ID
#> 1       6       0.8 2025-09-24  14     19      14        6
#> 2       7       0.8 2025-09-24  14     18      14        7
#> 3       8       0.8 2025-09-24  14     18      14        8
#> 4       9       0.8 2025-09-24  14     16      14        9
#> 5      10       0.8 2025-09-24  14     17      14       10
#> 6      11       0.6 2025-09-24  14     17      14       11
ggplot(FabaHeights25, aes(x = DAS, y = Height, group = Plant_ID, colour = factor(Treatment))) +
  geom_line() +
  geom_point() +
  scale_colour_gcTMB() +
  labs(x = "Days after sowing", y = "Height", colour = "Treatment") +
  theme_gcTMB()
```

![](growth-models_files/figure-html/unnamed-chunk-1-1.png)

## Fitting a growth curve

The main function is
[`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
with the response and the time in the formula, and the growth model in
`model`.

``` r

fit <- gcTMB(Height ~ DAS, data = FabaHeights25, model = "logistic")
summary(fit)
#> Call:
#> gcTMB(form = Height ~ DAS, data = FabaHeights25, model = "logistic")
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 200
#> Log-likelihood: -699.2 (df = 4), AIC: 1406, BIC: 1420
#> 
#> Coefficients:
#>                Estimate Std. Error t value Pr(>|t|)    
#> b1:(Intercept) 120.7851     3.6524   33.07   <2e-16 ***
#> b2:(Intercept)  30.7300     0.6822   45.05   <2e-16 ***
#> b3:(Intercept)  12.8808     0.9769   13.19   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual standard deviation: 8.043 on 197 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 3.4e-08
```

Starting values are found from the data by a linearisation of the curve:
for a given asymptote $`b_1`$, the logistic curve gives
$`\log(y / (b_1 - y)) = (t - b_2)/b_3`$, a straight line in time, so a
linear regression of the transformed mean responses on time gives
$`b_2`$ and $`b_3`$, and similarly for the other sigmoid curves. The
asymptote is profiled, as the observations often do not reach it yet.
[`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
shows the starting values; the `start` argument provides starting values
for some or all of the parameters, and the `fix` argument fixes
parameters at these values.

``` r

gcTMBstart(Height ~ DAS, data = FabaHeights25, model = "logistic")
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>      118.82055       33.02562       11.24957        0.00000        1.00000
```

The model is fitted by maximum likelihood. For gaussian (and lognormal)
models without random effects, the inference follows
[`nls()`](https://rdrr.io/r/stats/nls.html) by default: the residual
standard deviation is the square root of the unbiased residual variance
with n - p residual degrees of freedom, and confidence and prediction
intervals use t quantiles.

### Model comparison

All the growth models are fitted to the height data with two sets of
estimated parameters:

- $`b_1`$, $`b_2`$ and $`b_3`$, the default: $`b_4 = 0`$ and $`b_5 = 1`$
  are fixed;
- all five parameters, with an estimated threshold and asymmetry (on the
  log scale), `fix = c(b4 = FALSE, b5 = FALSE)`.

The beta, beta_capped, Chapman-Richards and Korf curves have no
asymmetry, so their fits with all parameters estimate $`b_4`$ only;
their $`b_4`$ is the start of growth (beta, beta_capped) or the
intercept (Chapman-Richards, Korf). The Chapman-Richards and Korf curves
start from zero, $`b_4 = 0`$ instead of their default breast height of
1.3, as the other curves. The heights of the faba beans do not decline
within the observed days, so the beta curve puts its end of growth
beyond them. The Preece-Baines curve, a model of human growth over two
decades rather than of the growth of a plant over a season, estimates
all five parameters in both sets. The straight line, which has only the
slope $`b_1`$ and the intercept $`b_2`$, is shown with the first set.
The coefficients are printed for the logistic model only.

[`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
fits the models of each set in one call, in parallel, with the same
arguments for all the models or, as for the start of the
Chapman-Richards and Korf curves, an argument for each model in a named
list.

``` r

growth <- c("logistic", "gompertz", "hill", "weibull", "beta", "beta_capped", "normal", "gamma", "chapmanrichards", "korf",
            "preecebaines")
# the forestry curves from zero at sowing, instead of their default breast height of 1.3
start0 <- list(chapmanrichards = c(b4 = 0), korf = c(b4 = 0))
allfits <- list("b1, b2, b3" = fitmodels(Height ~ DAS, data = FabaHeights25, models = c(growth, "linear"), start = start0),
                "b1, b2, b3, b4, b5" = fitmodels(Height ~ DAS, data = FabaHeights25, models = growth, start = start0,
                                                 fix = c(b4 = FALSE, b5 = FALSE), link = c(b5 = "log")))
#> Warning in warn_future_reexport_deprecation("availableCores"):
#> future::availableCores() is deprecated. Please use the identical
#> parallelly::availableCores() instead [base::tryCatch() -> tryCatchList() ->
#> tryCatchOne() -> doTryCatch() -> tryCatchList() -> tryCatchOne() ->
#> doTryCatch() -> base::withCallingHandlers() -> base::saveRDS() ->
#> base::do.call() -> base::(function (what, args, quote = FALSE, envir =
#> parent.frame()) { if (!is.list(args)) stop("second argument must be a list") if
#> (quote) args <- lapply(args, enquote) .Internal(do.call(what, args, envir))
#> })() -> (function (..., seed = NULL) { if (!is.null(seed)) { set.seed(seed) if
#> (requireNamespace("htmlwidgets", quietly = TRUE)) {
#> htmlwidgets::setWidgetIdSeed(seed) } } options(knitr.graphics.rel_path = FALSE)
#> rmarkdown::render(envir = globalenv(), ...) })() -> rmarkdown::render() ->
#> knitr::knit() -> knitr::process_file() -> xfun:::handle_error() ->
#> knitr::with_options() -> base::withCallingHandlers() -> knitr::process_group()
#> -> knitr::call_block() -> knitr::block_exec() -> knitr::eng_r() ->
#> knitr::in_input_dir() -> knitr::in_dir() -> knitr::evaluate() ->
#> evaluate::evaluate() -> base::withRestarts() -> withRestartList() ->
#> withOneRestart() -> doWithOneRestart() -> withRestartList() -> withOneRestart()
#> -> doWithOneRestart() -> evaluate::with_handlers() -> base::eval() -> eval() ->
#> base::withCallingHandlers() -> base::withVisible() -> base::eval() -> eval() ->
#> gcTMB::fitmodels() -> future::availableCores()]
lapply(allfits, function(f) coef(f$logistic))
#> $`b1, b2, b3`
#> b1:(Intercept) b2:(Intercept) b3:(Intercept)      log_sigma 
#>     120.785118      30.729981      12.880774       2.077235 
#> 
#> $`b1, b2, b3, b4, b5`
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) b5:(Intercept) 
#>    118.4713146     31.4087010     11.0248875      3.1840730      0.7784895 
#>      log_sigma 
#>      2.0770683
```

The models are not nested, but can be compared by information criteria:
each set is ranked by AIC, beside the concordance correlation, root mean
squared error and mean error of the population curves (`.m`, against the
mean observation of each time) and of the fitted values (`.c`, against
the observations), and the model each criterion selects. Fits where the
optimiser did not converge are listed below the table, and not ranked.

``` r

allfits[["b1, b2, b3"]]
#> Comparison of 12 growth models (Height ~ DAS), ranked by AIC:
#> 
#>  model           df logLik    AIC deltaAIC    BIC  CCC.m  CCC.c RMSE.m RMSE.c
#>  normal           4 -699.2 1406.4     0.00 1419.6 0.9687 0.9687 0.5275  7.981
#>  logistic         4 -699.2 1406.5     0.06 1419.7 0.9687 0.9687 0.5446  7.982
#>  beta             4 -699.4 1406.8     0.34 1419.9 0.9687 0.9687 0.6217  7.988
#>  beta_capped      4 -699.4 1406.8     0.34 1419.9 0.9687 0.9687 0.6217  7.988
#>  gompertz         4 -699.8 1407.7     1.25 1420.9 0.9686 0.9686 0.8224  8.006
#>  weibull          4 -699.9 1407.8     1.35 1421.0 0.9686 0.9686 0.8415  8.008
#>  gamma            4 -700.8 1409.7     3.27 1422.9 0.9683 0.9683  1.153  8.047
#>  hill             4 -700.9 1409.9     3.48 1423.1 0.9683 0.9683  1.182  8.051
#>  chapmanrichards  4 -701.0 1410.1     3.69 1423.3 0.9683 0.9683   1.21  8.055
#>  korf             4 -703.7 1415.3     8.93 1428.5 0.9674 0.9674  1.785  8.161
#>  linear           3 -718.8 1443.6    37.18 1453.5 0.9617 0.9617   3.75  8.803
#>  preecebaines     6 -699.2 1410.4          1430.2 0.9687 0.9687 0.5287  7.981
#>        ME.m       ME.c converged
#>   -0.003326  -0.003326       yes
#>   -0.006186  -0.006186       yes
#>     0.01753    0.01753       yes
#>     0.01753    0.01753       yes
#>     0.03618    0.03618       yes
#>     0.05968    0.05968       yes
#>     0.06805    0.06805       yes
#>     0.07395    0.07395       yes
#>     0.06537    0.06537       yes
#>     0.07156    0.07156       yes
#>  -1.421e-14 -1.515e-14       yes
#>  -7.682e-07 -7.682e-07        no
#> 
#> Models:
#>   logistic         logistic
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
#> Selected by each criterion (converged fits): AIC normal; AICsc normal; BIC normal; BICsc normal; BICc normal; CCC.m normal; CCC.c normal; RMSE.m normal; RMSE.c normal.
#> 
#> Not converged or failed, not ranked (summary() of a fit explains its warnings, with a fix):
#>   preecebaines: the largest absolute gradient is 0.0041
#> deltaAIC: the difference to the best model. CCC: concordance correlation, RMSE: root mean squared error, ME: mean error; .m marginal (the mean observation of each time against the population curves), .c conditional (the observations against the fitted curves, with the random effects), see ?criteria.
allfits[["b1, b2, b3, b4, b5"]]
#> Comparison of 11 growth models (Height ~ DAS), ranked by AIC:
#> 
#>  model           df logLik    AIC deltaAIC    BIC  CCC.m  CCC.c RMSE.m RMSE.c
#>  beta             5 -699.3 1408.7     0.00 1425.2 0.9687 0.9687 0.6066  7.987
#>  beta_capped      5 -699.3 1408.7     0.00 1425.2 0.9687 0.9687 0.6066  7.987
#>  chapmanrichards  5 -699.5 1409.0     0.28 1425.5 0.9686 0.9686 0.6751  7.992
#>  korf             5 -700.1 1410.2     1.54 1426.7 0.9684 0.9684 0.9271  8.018
#>  logistic         6 -699.2 1410.4     1.71 1430.2 0.9687 0.9687 0.5247  7.981
#>  normal           6 -699.2 1410.4     1.71 1430.2 0.9687 0.9687 0.5251  7.981
#>  preecebaines     6 -699.2 1410.4     1.72 1430.2 0.9687 0.9687 0.5287  7.981
#>  hill             6 -699.2 1410.4          1430.2 0.9687 0.9687 0.5179  7.981
#>  gompertz         6 -699.2 1410.4          1430.2 0.9687 0.9687 0.5249  7.981
#>  weibull          6 -699.2 1410.4          1430.2 0.9687 0.9687 0.5363  7.982
#>  gamma            6 -700.1 1412.2          1432.0 0.9686 0.9686 0.9255  8.017
#>        ME.m       ME.c converged
#>     0.00288    0.00288       yes
#>     0.00288    0.00288       yes
#>  -1.161e-11 -1.161e-11       yes
#>  -1.097e-07 -1.097e-07       yes
#>   1.233e-07  1.233e-07       yes
#>   6.933e-07  6.933e-07       yes
#>  -8.657e-08 -8.657e-08       yes
#>  -0.0003362 -0.0003362        no
#>  -1.039e-05 -1.039e-05        no
#>    0.004944   0.004944        no
#>     0.06136    0.06136        no
#> 
#> Models:
#>   logistic         logistic; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   gompertz         gompertz; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   hill             hill; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   weibull          weibull; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   beta             beta; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   beta_capped      beta_capped; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   normal           normal; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   gamma            gamma; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#>   chapmanrichards  chapmanrichards; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log"); start c(b4 = 0)
#>   korf             korf; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log"); start c(b4 = 0)
#>   preecebaines     preecebaines; fix c(b4 = FALSE, b5 = FALSE); link c(b5 = "log")
#> 
#> Selected by each criterion (converged fits): AIC beta; AICsc beta; BIC beta; BICsc beta; BICc beta; CCC.m logistic; CCC.c logistic; RMSE.m logistic; RMSE.c logistic.
#> 
#> Not converged or failed, not ranked (summary() of a fit explains its warnings, with a fix):
#>   gompertz: the Hessian is nearly singular; flat direction: b2:(Intercept) (+0.81), b5:(Intercept) (+0.42), b3:(Intercept) (+0.41); the largest absolute gradient is 0.0011
#>   hill: the optimiser did not converge: singular convergence (7); the Hessian is not positive definite; flat direction: b4:(Intercept) (+1.00)
#>   weibull: the optimiser did not converge: singular convergence (7); the Hessian is not positive definite; flat direction: b4:(Intercept) (+1.00)
#>   gamma: the optimiser did not converge: false convergence (8); the largest absolute gradient is 0.0021
#> deltaAIC: the difference to the best model. CCC: concordance correlation, RMSE: root mean squared error, ME: mean error; .m marginal (the mean observation of each time against the population curves), .c conditional (the observations against the fitted curves, with the random effects), see ?criteria.
```

The curves of both sets, each model in the same colour in both plots;
the colours of Set1 of ColorBrewer (without its yellow and grey),
extended to the twelve models:

``` r

ndm <- data.frame(DAS = seq(0, 80, by = 0.1))
modelcolours <- setNames(c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF",
                           "#17BECF", "#BCBD22", "#000080", "#000000", "#666666"),
                         c(growth, "linear"))
curveplot <- function(set){
  fs <- allfits[[set]]
  curves <- do.call(rbind, lapply(names(fs), function(m)
    data.frame(ndm, Height = predict(fs[[m]], newdata = ndm), model = m)))
  curves$model <- factor(curves$model, levels = names(modelcolours))
  ggplot(FabaHeights25, aes(x = DAS, y = Height)) +
    geom_point(colour = "grey80") +
    geom_line(data = curves, aes(colour = model), linewidth = 0.8) +
    scale_colour_manual(values = modelcolours, drop = TRUE) +
    labs(x = "Days after sowing", y = "Height", colour = "Model", title = paste("Estimated parameters:", set)) +
    theme_gcTMB()
}
print(curveplot("b1, b2, b3"))
```

![](growth-models_files/figure-html/unnamed-chunk-6-1.png)

``` r

print(curveplot("b1, b2, b3, b4, b5"))
```

![](growth-models_files/figure-html/unnamed-chunk-6-2.png)

The curves of the eleven growth models are close to each other within
the observed days, and differ mostly in their extrapolation. Estimating
$`b_4`$ and $`b_5`$ as well improves the AIC only of the
Chapman-Richards and Korf curves, through their intercept. The estimated
threshold $`b_4`$ is only identified by observations near it, such as
zero responses before the growth starts. The heights are positive at all
observation times, from day 14, so the thresholds of the logistic,
Gompertz and normal curves stay within a few days of zero, and the start
of growth of the beta curves just below it. For the Hill and Weibull
curves, which are zero up to $`t = 0`$ anyway, a threshold below zero
has no effect at all; the optimiser stops with the threshold at zero and
reports singular convergence, as the likelihood is flat in that
direction. The gamma curve, which is also zero up to $`t = 0`$, moves
its threshold far below zero and stops with false convergence. The
intercepts $`b_4`$ of the Chapman-Richards and Korf curves move well
above zero instead, to the height of the first observations. An
estimated threshold is more useful for counts with zeros before the
growth starts, as for the pods in the vignette *Fixed and random
effects*.

### Predictions

With `interval = "confidence"`,
[`predict()`](https://rdrr.io/r/stats/predict.html) adds standard errors
and confidence intervals for the mean response by the delta method; with
`interval = "prediction"`, the intervals are for a new observation
(shown in
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md)).

``` r

nd <- data.frame(DAS = seq(0, 80, by = 0.1))
ci <- predict(fit, newdata = nd, interval = "confidence")
ggplot(FabaHeights25, aes(x = DAS, y = Height)) +
  geom_ribbon(data = cbind(nd, ci), aes(x = DAS, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = gcTMBpalette(1), alpha = 0.25) +
  geom_line(data = cbind(nd, ci), aes(x = DAS, y = fit), colour = gcTMBpalette(1)) +
  geom_point() +
  labs(x = "Days after sowing", y = "Height") +
  theme_gcTMB()
```

![](growth-models_files/figure-html/unnamed-chunk-7-1.png)

#### Bootstrap confidence intervals

The delta method relies on the curve being close to linear in its
parameters near the estimates. A parametric bootstrap avoids this:
[`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
simulates new responses from the fitted model and fits the model again
to each of them. Passed to
[`predict()`](https://rdrr.io/r/stats/predict.html) by the `boot`
argument, the confidence intervals are the percentile intervals of the
bootstrap curves, and `se.fit` is their standard deviation. The same
bootstrap sample can be reused for the confidence intervals of the
coefficients and of
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
without fitting the models again.

``` r

bt <- bootstrap(fit, nsim = 500, seed = 1, progress = FALSE)
cib <- predict(fit, newdata = nd, interval = "confidence", boot = bt)
# delta method: shaded; bootstrap: dashed limits
ggplot(FabaHeights25, aes(x = DAS, y = Height)) +
  geom_ribbon(data = cbind(nd, ci), aes(x = DAS, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = gcTMBpalette(1), alpha = 0.25) +
  geom_line(data = cbind(nd, cib), aes(x = DAS, y = lwr), linetype = "dashed", colour = gcTMBpalette(2)[2]) +
  geom_line(data = cbind(nd, cib), aes(x = DAS, y = upr), linetype = "dashed", colour = gcTMBpalette(2)[2]) +
  geom_line(data = cbind(nd, ci), aes(x = DAS, y = fit), colour = gcTMBpalette(1)) +
  geom_point() +
  labs(x = "Days after sowing", y = "Height") +
  theme_gcTMB()
```

![](growth-models_files/figure-html/unnamed-chunk-8-1.png)

The two intervals nearly coincide here, as the curve is well determined
by 200 observations. Their widths show the differences, which are
largest beyond the observed days, where the curve depends on the
extrapolated asymptote:

``` r

widths <- rbind(data.frame(nd, width = ci$upr - ci$lwr, method = "delta method"),
                data.frame(nd, width = cib$upr - cib$lwr, method = "bootstrap"))
ggplot(widths, aes(x = DAS, y = width, linetype = method)) +
  geom_line() +
  labs(x = "Days after sowing", y = "Width of the 95% interval", linetype = NULL) +
  theme_gcTMB()
```

![](growth-models_files/figure-html/unnamed-chunk-9-1.png)

``` r

confint(fit, boot = bt)
#>                     2.5 %     97.5 %
#> b1:(Intercept) 114.964247 128.191830
#> b2:(Intercept)  29.439121  32.101261
#> b3:(Intercept)  11.249579  14.907878
#> sigma            7.222271   8.758511
```

### Scale or rate

With the inverse link for $`b_3`$, `link = c(b3 = "inverse")`, the
coefficient of $`b_3`$ is the rate $`1/b_3`$. Without covariates and
random effects on $`b_3`$ the fit is the same; with them, covariates and
random effects act additively on the rate instead of the scale.

``` r

fitr <- gcTMB(Height ~ DAS, data = FabaHeights25, link = c(b3 = "inverse"))
coef(fitr)
#> b1:(Intercept) b2:(Intercept) b3:(Intercept)      log_sigma 
#>   120.78511756    30.72998092     0.07763509     2.07723531
coef(fit)[["b3:(Intercept)"]]
#> [1] 12.88077
```

The shapes $`b_3`$ of the Weibull, gamma and Korf curves must be larger
than 1. Their default link is log$`(b_3 - 1)`$, `"logm1"`, so that every
value of the coefficients gives a valid shape, also with covariates and
random effects on $`b_3`$, and the optimiser cannot step to an invalid
one; their coefficients of $`b_3`$ are on that scale.
`link = c(b3 = "identity")` gives the shape itself, with the same fit
when $`b_3`$ has no covariates or random effects. The coefficient
$`b_2 > 0`$ of the Korf curve has the log link by default: it grows with
$`t^{b_3 - 1}`$, often to $`10^8`$ or more, where the optimiser fails on
its own scale; `link = c(b2 = "identity")` gives $`b_2`$ itself.

### Diagnostics

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
validation plots: residuals against the fitted values and against time,
and a normal QQ plot of the residuals. For the gaussian and lognormal
families these are the normalized residuals, which are independent
standard normal under the model, also with a correlation structure; for
the other families they are the randomised quantile residuals (Dunn and
Smyth, 1996). The data with the fitted curve are added as the last
graph; `type = "curves"` draws the curves alone. The repeated
measurements of the same plants are not independent; the random effects
of the plants (vignette *Fixed and random effects*) account for that.

``` r

plot(fit)
```

![](growth-models_files/figure-html/unnamed-chunk-11-1.png)

### Treatment effects

The parameters can depend on covariates through `fform`. Here the
treatment acts on the asymptote $`b_1`$ and the time of the maximum
growth rate $`b_2`$, with treatment contrasts: the coefficients
`b1:(Intercept)` and `b2:(Intercept)` are those of the first treatment
level, and `b1:trt0.3` etc. the differences of the other levels from it.
Without random effects, the repeated measurements of the plants are
treated as independent; the next vignette, *Fixed and random effects*,
accounts for them.

``` r

FabaHeights25$trt <- factor(FabaHeights25$Treatment)
trts <- data.frame(trt = levels(FabaHeights25$trt))
fittrt <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ trt, data = FabaHeights25)
coef(fittrt)
#> b1:(Intercept)      b1:trt0.3      b1:trt0.5      b1:trt0.6      b1:trt0.8 
#>    115.4809407     -1.7965762     10.1843932     11.1921924      8.7152239 
#> b2:(Intercept)      b2:trt0.3      b2:trt0.5      b2:trt0.6      b2:trt0.8 
#>     30.4324014     -1.3524739      0.5712574      1.0744939      1.2993757 
#> b3:(Intercept)      log_sigma 
#>     12.9539661      2.0255569
```

[`predict()`](https://rdrr.io/r/stats/predict.html) with
`type = "parameters"` gives the parameters of the curve of each
treatment; tests of the treatment effects and plots of the population
curves are in the vignette *Fixed and random effects*:

``` r

cbind(trts, predict(fittrt, newdata = trts, type = "parameters"))
#>   trt       b1       b2       b3
#> 1 0.1 115.4809 30.43240 12.95397
#> 2 0.3 113.6844 29.07993 12.95397
#> 3 0.5 125.6653 31.00366 12.95397
#> 4 0.6 126.6731 31.50690 12.95397
#> 5 0.8 124.1962 31.73178 12.95397
```

## References

Dunn, P.K. and Smyth, G.K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics* 5, 236–244.
<doi:10.1080/10618600.1996.10474708>.

Kuželka, K. and Marušák, R. (2015). KORFit: An efficient growth function
fitting tool. *Computers and Electronics in Agriculture* 116, 187–190.
<doi:10.1016/j.compag.2015.07.001>.

Preece, M.A. and Baines, M.J. (1978). A new family of mathematical
models describing the human growth curve. *Annals of Human Biology* 5,
1–24.

Richards, F.J. (1959). A flexible growth function for empirical use.
*Journal of Experimental Botany* 10, 290–300.

Yin, X., Goudriaan, J., Lantinga, E.A., Vos, J. and Spiertz, H.J.
(2003). A flexible sigmoid function of determinate growth. *Annals of
Botany* 91, 361–371.
