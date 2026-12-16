# gcTMB: Fitting Growth Curves Using the Template Model Builder

Fits non-linear growth curves over time by maximum likelihood using the
Template Model Builder ('TMB'). The logistic (Richards), Gompertz, Hill,
Weibull, normal, gamma, beta, Preece-Baines, Chapman-Richards and Korf
curves are available, parameterised by interpretable quantities such as
the asymptote and the time of maximum growth. Each parameter can depend
on covariates and have random effects, written as in 'nlme', and the
residuals can be autocorrelated and have heterogeneous variances.
Besides Gaussian and lognormal responses, counts and proportions are
modelled with Poisson, binomial, beta and negative binomial
distributions. Inference includes Wald, profile likelihood and bootstrap
confidence intervals, likelihood ratio tests, information criteria and
comparisons of parameters between curves, and derived quantities such as
the time to reach a given level, the maximum growth rate and the area
under the curve come with standard errors by automatic differentiation.

## Growth models and fitting

[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
fits the growth curves: logistic (Richards), Gompertz, Hill, Weibull,
normal and gamma, each with an asymmetry b5, the Chapman-Richards, beta
and Korf curves, and a straight line. The parameters are the asymptote
b1 (or the maximum growth rate, `b1type="rate"`), the time b2 of the
maximum growth rate or of half the asymptote, the scale, slope or shape
b3, the threshold b4 of a truncated curve and the asymmetry b5, each
with a link and optionally fixed; the Chapman-Richards and Korf
height-diameter models keep the parameters usual in forestry (see
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)).
[`gcTMBstart`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
gives the starting values and
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)
the settings of the optimisation and the inference.

## Effects, distributions and autocorrelation

Fixed effects of covariates on the parameters (`fform`) and random
effects (`rform`), correlated across parameters, with several terms,
nested or crossed factors and random slopes; the families gaussian,
lognormal, poisson, binomial, betabinomial, beta, nbinom1 and nbinom2;
and autocorrelated residuals within individuals,
[`corAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
[`corCAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
[`corExp`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
and
[`corGaus`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
(with a nugget for measurement error), and
[`corARMA`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
with [`ACF`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md)
for the autocorrelation function of the residuals.

## Inference

- [`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md),
  `coef`, `vcov`, `logLik`,
  [`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md);

- confidence intervals:
  [`confint.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
  (profile likelihood, Wald, bootstrap),
  [`profile.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md),
  [`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md);

- tests and model choice:
  [`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
  (likelihood ratio, F and parametric bootstrap tests),
  [`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
  (information and goodness-of-fit criteria),
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  (tests of the differences between curves: each curve against a
  reference, Dunnett, or all pairs, Tukey, with single-step adjustment).

## Timing and growth rates

[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
the times to reach a percentage of the asymptote or a given response,
and
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
the maximum growth rate, its timing and the fraction of the asymptote
reached then, with standard errors and `confint` and `profile` methods.

## Predictions, diagnostics and simulation

[`predict.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
(curves and parameters, with confidence and prediction intervals),
`fitted`,
[`residuals.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
(Pearson, randomised quantile, normalized),
[`plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)
(validation plots and curves),
[`viewcurves`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
(a shiny app to step through the observed curves of the individuals of
any data set),
[`simulate.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
(at the observed or new times and individuals), and
[`update.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/update.gcTMB.md)
(refit, or set the parameters of a true model for simulation).

## Extractors

[`fixef`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
[`ranef`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
[`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
`sigma`,
[`corpars`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
and
[`varpars`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
compatible with nlme and lme4 (see
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
Relation to nlme).

## Data and vignettes

The data sets
[`FabaHeights25`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights25.md)
and
[`FabaCounts23`](https://emilskindersoe.github.io/gcTMB/reference/FabaCounts23.md).
The vignettes:
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md),
an overview of most features;
[`vignette("growth-models")`](https://emilskindersoe.github.io/gcTMB/articles/growth-models.md),
[`vignette("fixed-random-effects")`](https://emilskindersoe.github.io/gcTMB/articles/fixed-random-effects.md),
[`vignette("timing-rates")`](https://emilskindersoe.github.io/gcTMB/articles/timing-rates.md),
[`vignette("correlation")`](https://emilskindersoe.github.io/gcTMB/articles/correlation.md),
[`vignette("variance")`](https://emilskindersoe.github.io/gcTMB/articles/variance.md)
and
[`vignette("simulation")`](https://emilskindersoe.github.io/gcTMB/articles/simulation.md).

## See also

Useful links:

- <https://emilskindersoe.github.io/gcTMB/>

- <https://github.com/EmilSkindersoe/gcTMB>

- Report bugs at <https://github.com/EmilSkindersoe/gcTMB/issues>

## Author

**Maintainer**: Emil Skindersoe <e.skindersoe@gmail.com>
([ORCID](https://orcid.org/0009-0000-2172-1614))

Authors:

- Emil Skindersoe <e.skindersoe@gmail.com>
  ([ORCID](https://orcid.org/0009-0000-2172-1614))
